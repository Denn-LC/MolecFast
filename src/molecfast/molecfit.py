import os
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy.io import fits


ESO = Path(os.environ.get("ESO_ROOT", Path.home() / "Software/ESO/reinstall/install"))
CALIB = ESO / "calib/molecfit-4.4.4"
ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "config/molecfit"
FAST = ROOT / "build/fasterlblrtm"
FAST_LBLRTM = ROOT / "external/FasterLBLRTM/dist/lblrtm"
MODEL_PRODUCTS = ("ATM_PARAMETERS", "BEST_FIT_PARAMETERS", "MODEL_MOLECULES")


def make_prefix(prefix, lblrtm):
    """Shadow TELLURICCORR_PATH: bin/lblrtm -> lblrtm, bin/lnfl -> ESO's lnfl."""
    for target in (lblrtm, ESO / "bin/lnfl"):
        if not Path(target).is_file():
            raise FileNotFoundError(f"missing executable: {target}")
    (prefix / "bin").mkdir(parents = True, exist_ok = True)
    for name, target in (("lblrtm", lblrtm), ("lnfl", ESO / "bin/lnfl")):
        link = prefix / "bin" / name
        link.unlink(missing_ok = True)
        link.symlink_to(target)
    return prefix


def short_prefix(prefix, folder):
    """CPL stores TELLURICCORR_PATH in one FITS card (max 33 chars) and calctrans reads it back,
    so molecfit gets a short symlink in folder pointing to the real prefix."""
    link = Path(folder) / "p"
    link.symlink_to(Path(prefix).resolve())
    if len(str(link)) > 33:
        raise ValueError(f"TELLURICCORR_PATH too long for a FITS card: {link}")
    return link


def run_recipe(name, work, files, *options):
    sof = work / f"{name}.sof"
    sof.write_text("".join(f"{path} {tag}\n" for path, tag in files))

    env = os.environ.copy()
    env["PATH"] = f"{ESO / 'bin'}{os.pathsep}{env['PATH']}"
    # Sarah's measured optimum under molecfit's parallel calls; stock LBLRTM ignores these
    env.setdefault("FASTER_LBLRTM_LAYER_THREADS", "4")
    env.setdefault("FASTER_LBLRTM_PLOT_THREADS", "4")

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


def run_calctrans(source, work):
    """Uses the model products in work; lblrtm comes from their TELLURICCORR_PATH header."""
    run_recipe("molecfit_calctrans", work, [
        (source, "SCIENCE"),
        *((work / f"{name}.fits", name) for name in MODEL_PRODUCTS),
        (CALIB / "XSHOOTER_NIR_mapping_atmospheric.fits", "MAPPING_ATMOSPHERIC"),
        (CALIB / "XSHOOTER_NIR_mapping_convolve.fits", "MAPPING_CONVOLVE"),
    ])


def run_molecfit(source, star_id, telluriccorr_path = None, keep = None):
    """telluriccorr_path: prefix holding bin/lblrtm and bin/lnfl; None = FasterLBLRTM, ESO = stock.
    keep: optional folder to save the molecfit_model products in."""
    if telluriccorr_path is None:
        telluriccorr_path = make_prefix(FAST, FAST_LBLRTM)
    source = Path(source).resolve()
    corrected = Path("data/processed") / star_id / f"{source.stem}_corrected.fits"
    corrected.parent.mkdir(parents = True, exist_ok = True)

    with TemporaryDirectory(dir = corrected.parent) as folder, \
         TemporaryDirectory(prefix = "mf-", dir = "/tmp") as short:
        work = Path(folder).resolve()
        link = short_prefix(telluriccorr_path, short)
        rescaled = work / f"{source.stem}_rescaled.fits"

        with fits.open(source, memmap = False) as hdus:
            header = hdus[0].header
            if header.get("DISPELEM") != "NIR":
                raise ValueError(f"{source.name}: expected a NIR spectrum")

            slit = float(header["ESO INS OPTI5 NAME"].split("x")[0])
            data = hdus[1].data
            scale = np.nanmedian(data["FLUX"])

            if not np.isfinite(scale) or scale <= 0:
                raise ValueError(f"{source.name}: invalid median flux")

            data["FLUX"] /= scale
            data["ERR"] /= scale
            hdus.writeto(rescaled, checksum = True)

        run_recipe("molecfit_model", work, [
            (rescaled, "SCIENCE"),
            (CALIB / "XSHOOTER_NIR_molecules.fits", "MOLECULES"),
            (CALIB / "XSHOOTER_NIR_range_wl_inc.fits", "WAVE_INCLUDE"),
            (CALIB / "XSHOOTER_NIR_range_pix_exc.fits", "PIXEL_EXCLUDE"),
        ], f"--SLIT_WIDTH_VALUE={slit}",
           f"--TELLURICCORR_PATH={link}")

        if keep:
            Path(keep).mkdir(parents = True, exist_ok = True)
            for name in MODEL_PRODUCTS:
                shutil.copy(work / f"{name}.fits", keep)

        run_calctrans(source, work)

        run_recipe("molecfit_correct", work, [
            (source, "SCIENCE"),
            (work / "TELLURIC_CORR.fits", "TELLURIC_CORR"),
            (work / "TELLURIC_DATA.fits", "TELLURIC_DATA"),
            (CALIB / "XSHOOTER_NIR_mapping_correct.fits", "MAPPING_CORRECT"),
        ])

        product = work / f"SCIENCE_TELLURIC_CORR_{source.name}"
        attach_table(product, work / "TELLURIC_DATA.fits", "TELLURIC_DATA")
        attach_table(product, work / "BEST_FIT_PARAMETERS.fits", "BEST_FIT_PARAMETERS")
        product.replace(corrected)

    return corrected