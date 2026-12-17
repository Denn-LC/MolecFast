import os
import shutil
import subprocess
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import contextmanager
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
# peak memory of one run, all processes summed: 2.2 GB measured for NIR, 1.1 GB for VIS
MEM_PEAK_BYTES = 3 * 2 ** 30
# X-shooter arms molecfit has calibration files for, and the header card holding each arm's slit (as in ESO Reflex)
SLIT_KEYWORDS = {"VIS": "ESO INS OPTI4 NAME", "NIR": "ESO INS OPTI5 NAME"}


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


def run_recipe(name, work, files, options = None, threads = None):
    """Run one molecfit recipe; options = {PARAMETER: value} on top of config/molecfit/<name>.rc.
    Returns [(recipe, item, value)] describing the run, for the product's provenance table."""
    options = {k: str(v) for k, v in (options or {}).items()}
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
        f"--log-file={name}.log",
        f"--recipe-config={CONFIG / (name + '.rc')}",
        name,
        *(f"--{k}={v}" for k, v in options.items()),
        sof,
    ], cwd = work, env = env, check = True,
       stdout = subprocess.PIPE, stderr = subprocess.STDOUT, text = True)
    return [(name, f"SOF {tag}", str(path)) for path, tag in files] + [(name, k, v) for k, v in options.items()]


def attach_table(product, table, name):
    with fits.open(product, mode = "update") as hdus:
        if name not in hdus:
            with fits.open(table) as tables:
                extension = tables[1].copy()
                extension.name = name
                hdus.append(extension)


def xshooter_arm(header, name = "spectrum"):
    arm = header.get("DISPELEM")
    if header.get("INSTRUME") != "XSHOOTER" or arm not in SLIT_KEYWORDS:
        raise ValueError(f"{name}: expected an X-shooter {'/'.join(SLIT_KEYWORDS)} spectrum, "
                         f"got {header.get('INSTRUME')} {arm}")
    return arm


def calib(arm, name):
    return CALIB / f"XSHOOTER_{arm}_{name}.fits"


def run_calctrans(source, work, threads = None, options = None):
    """Uses the model products in work; lblrtm comes from their TELLURICCORR_PATH header."""
    arm = xshooter_arm(fits.getheader(source), Path(source).name)
    return run_recipe("molecfit_calctrans", work, [
        (source, "SCIENCE"),
        *((work / f"{name}.fits", name) for name in MODEL_PRODUCTS),
        (calib(arm, "mapping_atmospheric"), "MAPPING_ATMOSPHERIC"),
        (calib(arm, "mapping_convolve"), "MAPPING_CONVOLVE"),
    ], options, threads)


def rescale(source, target):
    """Copy of source with FLUX and ERR divided by the median flux (molecfit fits O(1) values best)."""
    with fits.open(source, memmap = False) as hdus:
        data = hdus[1].data
        scale = np.nanmedian(data["FLUX"])
        if not np.isfinite(scale) or scale <= 0:
            raise ValueError(f"{Path(source).name}: invalid median flux")
        data["FLUX"] /= scale
        data["ERR"] /= scale
        hdus.writeto(target, checksum = True)


def write_provenance(product, ran, lblrtm, standard):
    """Every parameter each recipe ran with (.rc defaults + options) and every input file, as a
    MOLECFAST_PARAMETERS table; molecfit's own header cards cut long values at 33 characters."""
    from .params import defaults
    rows = [("molecfast", "LBLRTM", str(lblrtm))]
    for recipe in dict.fromkeys(r for r, _, _ in ran):
        used = defaults(recipe) | {k: v for r, k, v in ran if r == recipe and not k.startswith("SOF ")}
        rows += [(recipe, k, v) for r, k, v in ran if r == recipe and k.startswith("SOF ")]
        rows += [(recipe, k, v) for k, v in used.items()]
    table = fits.BinTableHDU.from_columns([
        fits.Column(name = name, format = f"{max(1, max(len(row[i]) for row in rows))}A",
                    array = [row[i] for row in rows])
        for i, name in enumerate(("recipe", "parameter", "value"))], name = "MOLECFAST_PARAMETERS")
    # short header value: CPL cannot read the CONTINUE cards a long path would need
    kind = {FAST_LBLRTM.resolve(): "FasterLBLRTM", (ESO / "bin/lblrtm").resolve(): "ESO stock"}.get(lblrtm, "other")
    with fits.open(product, mode = "update") as hdus:
        hdus.append(table)
        hdus[0].header["HIERARCH MOLECFAST LBLRTM"] = (kind, "LBLRTM build used")
        if standard:
            hdus[0].header["HIERARCH MOLECFAST STANDARD"] = Path(standard).name  # telluric model fitted on this


def output_path(source, out_dir):
    return Path(out_dir) / f"{Path(source).stem}_corrected.fits"


def duplicate_outputs(sources, out_dir):
    """{output: [sources]} for outputs more than one source would write (same file name)."""
    by_output = {}
    for source in sources:
        by_output.setdefault(output_path(source, out_dir), []).append(Path(source))
    return {out: srcs for out, srcs in by_output.items() if len(srcs) > 1}


@contextmanager
def claim(path, overwrite):
    """One run at a time writes path, across threads and processes (an O_EXCL lock file next to it);
    an existing path is refused unless overwrite."""
    lock = path.with_name(path.name + ".lock")
    try:
        os.close(os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY))
    except FileExistsError:
        raise FileExistsError(f"{path.name} is being written by another run "
                              f"(if none is running, a crashed run left {lock}: delete it)") from None
    try:
        if path.exists() and not overwrite:
            raise FileExistsError(f"{path} exists; pass --overwrite (GUI: confirm) to replace it")
        yield
    finally:
        lock.unlink(missing_ok = True)


def run_molecfit(source, out_dir, telluriccorr_path = None, keep = None, threads = None,
                 params = None, standard = None, progress = None, overwrite = False):
    """Telluric-correct one X-shooter VIS or NIR spectrum into out_dir/<stem>_corrected.fits.

    telluriccorr_path: prefix holding bin/lblrtm and bin/lnfl; None = FasterLBLRTM, ESO = stock.
    keep: optional folder to save the molecfit_model products in.
    threads: LBLRTM threads per call; None = auto from the CPUs available.
    params: {recipe: {PARAMETER: value}} overriding config/molecfit/*.rc and the arm's ESO tables
            (a parameter that is not NULL wins over its table, e.g. WAVE_INCLUDE).
    standard: telluric standard star of the same arm to fit the model on; None = fit source itself.
              shortcut: a batch with one standard refits it per spectrum; fit once and reuse the
              model products if such batches get big.
    progress: optional callable, given each step's name ("model", "calctrans", "correct") as it starts.
    overwrite: replace an existing output; otherwise FileExistsError before anything runs.
    On failure the esorex logs are kept as out_dir/<stem>.failed.log.
    """
    progress = progress or (lambda step: None)
    if telluriccorr_path is None:
        telluriccorr_path = make_prefix(FAST, FAST_LBLRTM)
    params = params or {}
    source = Path(source).resolve()
    fit_on = Path(standard).resolve() if standard else source
    out_dir = Path(out_dir)
    corrected = output_path(source, out_dir)
    out_dir.mkdir(parents = True, exist_ok = True)

    header = fits.getheader(source)
    arm = xshooter_arm(header, source.name)
    if standard:
        fit_header = fits.getheader(fit_on)
        if xshooter_arm(fit_header, fit_on.name) != arm:
            raise ValueError(f"{fit_on.name} is {fit_header['DISPELEM']}, {source.name} is {arm}: use a standard of the same arm")
    else:
        fit_header = header

    with claim(corrected, overwrite), TemporaryDirectory(dir = out_dir) as folder, \
         TemporaryDirectory(prefix = "mf-", dir = "/tmp") as short:
        work = Path(folder).resolve()
        link = short_prefix(telluriccorr_path, short)
        rescaled = work / f"{fit_on.stem}_rescaled.fits"
        rescale(fit_on, rescaled)

        try:
            # ESO ships no VIS pixel-exclude table
            pix_exc = calib(arm, "range_pix_exc")
            progress("model")
            ran = run_recipe("molecfit_model", work, [
                (rescaled, "SCIENCE"),
                (calib(arm, "molecules"), "MOLECULES"),
                (calib(arm, "range_wl_inc"), "WAVE_INCLUDE"),
                *([(pix_exc, "PIXEL_EXCLUDE")] if pix_exc.exists() else []),
            ], {"SLIT_WIDTH_VALUE": float(fit_header[SLIT_KEYWORDS[arm]].split("x")[0]),
                **params.get("molecfit_model", {}),
                "TELLURICCORR_PATH": link}, threads)
            # molecfit_model exits 0 with empty products when it finds nothing to fit (e.g. no valid ranges)
            with fits.open(work / "ATM_PARAMETERS.fits") as atm:
                fitted = len(atm) > 1
            if not fitted:
                raise RuntimeError(f"{fit_on.name}: molecfit_model produced no fit; see {source.stem}.failed.log")

            if keep:
                Path(keep).mkdir(parents = True, exist_ok = True)
                for name in MODEL_PRODUCTS:
                    shutil.copy(work / f"{name}.fits", keep)

            progress("calctrans")
            ran += run_calctrans(source, work, threads, params.get("molecfit_calctrans"))

            progress("correct")
            ran += run_recipe("molecfit_correct", work, [
                (source, "SCIENCE"),
                (work / "TELLURIC_CORR.fits", "TELLURIC_CORR"),
                (work / "TELLURIC_DATA.fits", "TELLURIC_DATA"),
                (calib(arm, "mapping_correct"), "MAPPING_CORRECT"),
            ], params.get("molecfit_correct"), threads)
        except (subprocess.CalledProcessError, RuntimeError):
            logs = sorted(work.glob("molecfit_*.log"), key = os.path.getmtime)
            (out_dir / f"{source.stem}.failed.log").write_text("".join(log.read_text() for log in logs))
            raise

        product = work / f"SCIENCE_TELLURIC_CORR_{source.name}"
        attach_table(product, work / "TELLURIC_DATA.fits", "TELLURIC_DATA")
        attach_table(product, work / "BEST_FIT_PARAMETERS.fits", "BEST_FIT_PARAMETERS")
        attach_table(product, work / "BEST_FIT_MODEL.fits", "BEST_FIT_MODEL")
        # record lasting paths: the link's target, the real input; intermediates by name (this folder goes)
        lasting = {str(link): str(Path(telluriccorr_path).resolve()), str(rescaled): f"{fit_on} (median-rescaled)"}
        ran = [(r, k, lasting.get(v, f"intermediate {Path(v).name}" if v.startswith(str(work)) else v))
               for r, k, v in ran]
        write_provenance(product, ran, (Path(telluriccorr_path) / "bin/lblrtm").resolve(), standard)
        product.replace(corrected)

    return corrected


def disk_jobs(out_dir):
    """How many runs fit in the free space of out_dir's filesystem."""
    path = Path(out_dir).resolve()
    while not path.exists():
        path = path.parent
    return shutil.disk_usage(path).free // WORK_PEAK_BYTES


def mem_jobs():
    """How many runs fit in the memory available now (Linux /proc/meminfo)."""
    for line in Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemAvailable:"):
            return int(line.split()[1]) * 1024 // MEM_PEAK_BYTES
    return 1


def run_many(sources, out_dir, jobs = None, on_done = None, **options):
    """Correct many spectra, jobs at a time (None = auto); options go to run_molecfit.
    on_done(source, result) is called as each finishes. Returns {source: output path or exception}."""
    sources = [Path(s) for s in sources]
    clashes = duplicate_outputs(sources, out_dir)
    if clashes:
        raise ValueError("these inputs would write the same output file; rename them or use separate "
                         "output folders:\n" + "\n".join(f"  {out.name}: {', '.join(map(str, srcs))}"
                                                        for out, srcs in clashes.items()))
    jobs = jobs or default_jobs(len(sources), out_dir)
    if disk_jobs(out_dir) < jobs:
        print(f"warning: {out_dir} has room for {disk_jobs(out_dir)} runs at once "
              f"(~{WORK_PEAK_BYTES // 2 ** 30} GB scratch each), {jobs} requested; runs may fail", flush = True)
    if mem_jobs() < jobs:
        print(f"warning: memory available for {mem_jobs()} runs at once "
              f"(~{MEM_PEAK_BYTES // 2 ** 30} GB each), {jobs} requested; runs may fail", flush = True)
    threads = lblrtm_threads()

    def one(source):
        try:
            return run_molecfit(source, out_dir, threads = threads, **options)
        except Exception as error:  # one bad file must not stop the batch
            return error

    with ThreadPoolExecutor(jobs) as pool:
        futures = {pool.submit(one, source): source for source in sources}
        for future in as_completed(futures):
            if on_done:
                on_done(futures[future], future.result())
    return {source: future.result() for future, source in futures.items()}


def default_jobs(n_files, out_dir):
    # shortcut: 1 job per 3 CPUs was the best of 1-4 jobs on a 12-CPU machine; re-measure on bigger ones
    return max(1, min(n_files, cpus() // 3, disk_jobs(out_dir), mem_jobs()))
