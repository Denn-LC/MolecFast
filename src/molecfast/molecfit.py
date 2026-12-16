import os
import shutil
import subprocess
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy.io import fits


def find_eso():
    """ESO install prefix: $ESO_ROOT, else the prefix of the esorex on PATH."""
    if "ESO_ROOT" in os.environ:
        eso = Path(os.environ["ESO_ROOT"]).expanduser()
    elif shutil.which("esorex"):
        eso = Path(shutil.which("esorex")).resolve().parents[1]
    else:
        raise RuntimeError("ESO pipeline not found: put esorex on PATH or set ESO_ROOT to the install prefix")
    if not (eso / "bin/esorex").is_file():
        raise RuntimeError(f"{eso} has no bin/esorex; set ESO_ROOT to the ESO install prefix")
    return eso


def find_calib(eso):
    calibs = sorted((eso / "calib").glob("molecfit-*"))
    if not calibs:
        raise RuntimeError(f"no molecfit calibration folder in {eso / 'calib'}")
    return calibs[-1]


ESO = find_eso()
CALIB = find_calib(ESO)
ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "config/molecfit"
FAST = ROOT / "build/fasterlblrtm"
FAST_LBLRTM = ROOT / "external/FasterLBLRTM/dist/lblrtm"
MODEL_PRODUCTS = ("ATM_PARAMETERS", "BEST_FIT_PARAMETERS", "MODEL_MOLECULES")
# molecfit runs about this many LBLRTM wavelength ranges at once (OpenMP over ranges)
CONCURRENT_RANGES = 4
# molecfit keeps every LBLRTM call's TAPE files until the run ends: 8.6 GB peak measured for one NIR run
WORK_PEAK_BYTES = 10 * 2 ** 30


def cpus():
    """CPUs this process may use (respects taskset and container limits)."""
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


def lblrtm_threads():
    """Threads per LBLRTM call: concurrent ranges x threads fills the CPUs. Not divided by parallel
    jobs: extra jobs fill the gaps between a run's LBLRTM bursts (measured 26% faster with 4 jobs)."""
    return max(1, cpus() // CONCURRENT_RANGES)


def make_prefix(prefix, lblrtm):
    """Shadow TELLURICCORR_PATH: bin/lblrtm -> lblrtm, bin/lnfl -> ESO's lnfl."""
    for target in (lblrtm, ESO / "bin/lnfl"):
        if not Path(target).is_file():
            raise FileNotFoundError(f"missing executable: {target}")
    (prefix / "bin").mkdir(parents = True, exist_ok = True)
    for name, target in (("lblrtm", lblrtm), ("lnfl", ESO / "bin/lnfl")):
        # build under a unique name, then rename: atomic, so concurrent runs never see a missing link
        tmp = prefix / "bin" / f".{name}.{os.getpid()}.{threading.get_ident()}"
        tmp.unlink(missing_ok = True)
        tmp.symlink_to(target)
        os.replace(tmp, prefix / "bin" / name)
    return prefix


def short_prefix(prefix, folder):
    """CPL stores TELLURICCORR_PATH in one FITS card (max 33 chars) and calctrans reads it back,
    so molecfit gets a short symlink in folder pointing to the real prefix."""
    link = Path(folder) / "p"
    link.symlink_to(Path(prefix).resolve())
    if len(str(link)) > 33:
        raise ValueError(f"TELLURICCORR_PATH too long for a FITS card: {link}")
    return link


def run_recipe(name, work, files, *options, threads = None):
    sof = work / f"{name}.sof"
    sof.write_text("".join(f"{path} {tag}\n" for path, tag in files))

    env = os.environ.copy()
    env["PATH"] = f"{ESO / 'bin'}{os.pathsep}{env['PATH']}"
    # user settings win; stock LBLRTM ignores these
    threads = str(threads or lblrtm_threads())
    env.setdefault("FASTER_LBLRTM_LAYER_THREADS", threads)
    env.setdefault("FASTER_LBLRTM_PLOT_THREADS", threads)

    subprocess.run([
        ESO / "bin/esorex",
        "--suppress-prefix=TRUE",
        f"--output-dir={work}",
        f"--log-dir={work}",
        f"--recipe-config={CONFIG / (name + '.rc')}",
        name,
        *options,
        sof,
    ], cwd = work, env = env, check = True,
       stdout = subprocess.PIPE, stderr = subprocess.STDOUT, text = True)


def attach_table(product, table, name):
    with fits.open(product, mode = "update") as hdus:
        if name not in hdus:
            with fits.open(table) as tables:
                extension = tables[1].copy()
                extension.name = name
                hdus.append(extension)


def run_calctrans(source, work, threads = None):
    """Uses the model products in work; lblrtm comes from their TELLURICCORR_PATH header."""
    run_recipe("molecfit_calctrans", work, [
        (source, "SCIENCE"),
        *((work / f"{name}.fits", name) for name in MODEL_PRODUCTS),
        (CALIB / "XSHOOTER_NIR_mapping_atmospheric.fits", "MAPPING_ATMOSPHERIC"),
        (CALIB / "XSHOOTER_NIR_mapping_convolve.fits", "MAPPING_CONVOLVE"),
    ], threads = threads)


def run_molecfit(source, out_dir, telluriccorr_path = None, keep = None, threads = None):
    """Telluric-correct one X-shooter NIR spectrum into out_dir/<stem>_corrected.fits.

    telluriccorr_path: prefix holding bin/lblrtm and bin/lnfl; None = FasterLBLRTM, ESO = stock.
    keep: optional folder to save the molecfit_model products in.
    threads: LBLRTM threads per call; None = auto from the CPUs available.
    On failure the esorex log is kept as out_dir/<stem>.failed.log.
    """
    if telluriccorr_path is None:
        telluriccorr_path = make_prefix(FAST, FAST_LBLRTM)
    source = Path(source).resolve()
    out_dir = Path(out_dir)
    corrected = out_dir / f"{source.stem}_corrected.fits"
    out_dir.mkdir(parents = True, exist_ok = True)

    with TemporaryDirectory(dir = out_dir) as folder, \
         TemporaryDirectory(prefix = "mf-", dir = "/tmp") as short:
        work = Path(folder).resolve()
        link = short_prefix(telluriccorr_path, short)
        rescaled = work / f"{source.stem}_rescaled.fits"

        with fits.open(source, memmap = False) as hdus:
            header = hdus[0].header
            if header.get("DISPELEM") != "NIR":
                raise ValueError(f"{source.name}: expected an X-shooter NIR spectrum")

            slit = float(header["ESO INS OPTI5 NAME"].split("x")[0])
            data = hdus[1].data
            scale = np.nanmedian(data["FLUX"])

            if not np.isfinite(scale) or scale <= 0:
                raise ValueError(f"{source.name}: invalid median flux")

            data["FLUX"] /= scale
            data["ERR"] /= scale
            hdus.writeto(rescaled, checksum = True)

        try:
            run_recipe("molecfit_model", work, [
                (rescaled, "SCIENCE"),
                (CALIB / "XSHOOTER_NIR_molecules.fits", "MOLECULES"),
                (CALIB / "XSHOOTER_NIR_range_wl_inc.fits", "WAVE_INCLUDE"),
                (CALIB / "XSHOOTER_NIR_range_pix_exc.fits", "PIXEL_EXCLUDE"),
            ], f"--SLIT_WIDTH_VALUE={slit}",
               f"--TELLURICCORR_PATH={link}", threads = threads)

            if keep:
                Path(keep).mkdir(parents = True, exist_ok = True)
                for name in MODEL_PRODUCTS:
                    shutil.copy(work / f"{name}.fits", keep)

            run_calctrans(source, work, threads)

            run_recipe("molecfit_correct", work, [
                (source, "SCIENCE"),
                (work / "TELLURIC_CORR.fits", "TELLURIC_CORR"),
                (work / "TELLURIC_DATA.fits", "TELLURIC_DATA"),
                (CALIB / "XSHOOTER_NIR_mapping_correct.fits", "MAPPING_CORRECT"),
            ], threads = threads)
        except subprocess.CalledProcessError:
            if (work / "esorex.log").exists():
                shutil.copy(work / "esorex.log", out_dir / f"{source.stem}.failed.log")
            raise

        product = work / f"SCIENCE_TELLURIC_CORR_{source.name}"
        attach_table(product, work / "TELLURIC_DATA.fits", "TELLURIC_DATA")
        attach_table(product, work / "BEST_FIT_PARAMETERS.fits", "BEST_FIT_PARAMETERS")
        product.replace(corrected)

    return corrected


def disk_jobs(out_dir):
    """How many runs fit in the free space of out_dir's filesystem."""
    path = Path(out_dir).resolve()
    while not path.exists():
        path = path.parent
    return shutil.disk_usage(path).free // WORK_PEAK_BYTES


def run_many(sources, out_dir, jobs = None):
    """Correct many spectra, jobs at a time (None = auto). Returns {source: output path or exception}."""
    sources = [Path(s) for s in sources]
    jobs = jobs or default_jobs(len(sources), out_dir)
    if disk_jobs(out_dir) < jobs:
        print(f"warning: {out_dir} has room for {disk_jobs(out_dir)} runs at once "
              f"(~{WORK_PEAK_BYTES // 2 ** 30} GB scratch each), {jobs} requested; runs may fail")
    threads = lblrtm_threads()

    def one(source):
        try:
            return run_molecfit(source, out_dir, threads = threads)
        except Exception as error:  # one bad file must not stop the batch
            return error

    with ThreadPoolExecutor(jobs) as pool:
        return dict(zip(sources, pool.map(one, sources)))


def default_jobs(n_files, out_dir):
    # shortcut: 1 job per 3 CPUs, best of 1-4 jobs on a 12-CPU machine (no RAM check); re-measure on bigger ones
    return max(1, min(n_files, cpus() // 3, disk_jobs(out_dir)))
