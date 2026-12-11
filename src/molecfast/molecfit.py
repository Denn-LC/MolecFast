import os
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy.io import fits


ESO = Path(os.environ.get("ESO_ROOT", Path.home() / "Software/ESO/reinstall/install"))
CALIB = ESO / "calib/molecfit-4.4.4"
CONFIG = Path(__file__).resolve().parents[2] / "config/molecfit"


def run_recipe(name, work, files, *options):
    sof = work / f"{name}.sof"
    sof.write_text("".join(f"{path} {tag}\n" for path, tag in files))

    env = os.environ.copy()
    env["PATH"] = f"{ESO / 'bin'}{os.pathsep}{env['PATH']}"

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


def attach_telluric_data(product, table):
    with fits.open(product, mode = "update") as hdus:
        if "TELLURIC_DATA" not in hdus:
            with fits.open(table) as tables:
                corrected_flux = tables[1].copy()
                corrected_flux.name = "TELLURIC_DATA"
                hdus.append(corrected_flux)


def run_molecfit(source, star_id):
    source = source.resolve()
    corrected = Path("data/processed") / star_id / f"{source.stem}_corrected.fits"
    corrected.parent.mkdir(parents = True, exist_ok = True)

    with TemporaryDirectory(dir = corrected.parent) as folder:
        work = Path(folder).resolve()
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
        ], f"--SLIT_WIDTH_VALUE={slit}")

        run_recipe("molecfit_calctrans", work, [
            (source, "SCIENCE"),
            (work / "ATM_PARAMETERS.fits", "ATM_PARAMETERS"),
            (work / "BEST_FIT_PARAMETERS.fits", "BEST_FIT_PARAMETERS"),
            (work / "MODEL_MOLECULES.fits", "MODEL_MOLECULES"),
            (CALIB / "XSHOOTER_NIR_mapping_atmospheric.fits", "MAPPING_ATMOSPHERIC"),
            (CALIB / "XSHOOTER_NIR_mapping_convolve.fits", "MAPPING_CONVOLVE"),
        ])

        run_recipe("molecfit_correct", work, [
            (source, "SCIENCE"),
            (work / "TELLURIC_CORR.fits", "TELLURIC_CORR"),
            (work / "TELLURIC_DATA.fits", "TELLURIC_DATA"),
            (CALIB / "XSHOOTER_NIR_mapping_correct.fits", "MAPPING_CORRECT"),
        ])

        product = work / f"SCIENCE_TELLURIC_CORR_{source.name}"
        attach_telluric_data(product, work / "TELLURIC_DATA.fits")
        product.replace(corrected)

    return corrected