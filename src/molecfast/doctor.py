"""molecfast --doctor: check everything a run needs, and say how to fix what is missing."""
import importlib.util
import os
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
# the line database FasterLBLRTM (main = LBLRTM 12.11) was validated with, as installed by molecfit 4.4.4
TESTED_LINE_DB = "aer_v_3.8.1.2"
CALIB_FILES = ("molecules", "range_wl_inc", "mapping_atmospheric", "mapping_convolve", "mapping_correct")


class Report:
    def __init__(self):
        self.failures = self.warnings = 0

    def ok(self, text):
        print(f"  ok    {text}")

    def warn(self, text, fix = ""):
        self.warnings += 1
        print(f"  WARN  {text}" + (f"\n        -> {fix}" if fix else ""))

    def fail(self, text, fix = ""):
        self.failures += 1
        print(f"  FAIL  {text}" + (f"\n        -> {fix}" if fix else ""))

    def check(self, good, text, problem, fix, required = True):
        if good:
            self.ok(text)
        else:
            (self.fail if required else self.warn)(problem, fix)
        return good


def doctor(out_dir = "."):
    """Prints every check; returns the number of failures (warnings do not count)."""
    r = Report()

    print("Python packages (required)")
    for module in ("numpy", "astropy"):
        r.check(importlib.util.find_spec(module), module, f"{module} missing", "run: uv sync")
    print("Python packages (optional, molecfast-gui only)")
    for module in ("PySide6", "pyqtgraph"):
        r.check(importlib.util.find_spec(module), module, f"{module} missing: the GUI will not start "
                "(the CLI does not need it)", "run: uv sync --extra gui", required = False)

    print("ESO Molecfit")
    try:
        from . import molecfit as mf
    except RuntimeError as error:  # ESO install or calibration not found at import
        r.fail(str(error), "install ESO Molecfit 4.4.x, then put its esorex on PATH or set ESO_ROOT")
        return summary(r)
    r.ok(f"install {mf.ESO}")
    recipes = subprocess.run([mf.ESO / "bin/esorex", "--recipes"], capture_output = True, text = True).stdout
    for recipe in ("molecfit_model", "molecfit_calctrans", "molecfit_correct"):
        r.check(f" {recipe} " in recipes, f"recipe {recipe}", f"esorex has no {recipe}",
                "reinstall the ESO molecfit pipeline kit")
    r.ok(f"calibration {mf.CALIB}")
    for arm in mf.SLIT_KEYWORDS:
        missing = [name for name in CALIB_FILES if not mf.calib(arm, name).is_file()]
        r.check(not missing, f"{arm} calibration files", f"{arm}: missing {', '.join(missing)} in {mf.CALIB}",
                "reinstall the molecfit calibration kit")
    for name in ("lnfl", "lblrtm"):
        r.check(os.access(mf.ESO / "bin" / name, os.X_OK), f"stock {name}", f"{mf.ESO / 'bin' / name} missing",
                "reinstall the molecfit third-party kit")
    hitran = mf.ESO / "share/molecfit/data/hitran"
    found = sorted(p.name for p in hitran.glob("aer_v_*"))
    if found == [TESTED_LINE_DB]:
        r.ok(f"line database {TESTED_LINE_DB} (the one FasterLBLRTM was validated with)")
    else:
        r.warn(f"line database {found or 'not found'} in {hitran}: FasterLBLRTM is only validated with "
               f"{TESTED_LINE_DB} (molecfit 4.4.4)",
               "untested combination: run scripts/validate_lblrtm.py on one of your spectra before trusting results")

    print("FasterLBLRTM")
    if not (ROOT / "external/FasterLBLRTM/Makefile").is_file():
        r.fail("submodule external/FasterLBLRTM is empty", "run: git submodule update --init")
    elif r.check(os.access(mf.FAST_LBLRTM, os.X_OK), f"built {mf.FAST_LBLRTM}", f"{mf.FAST_LBLRTM} not built",
                 "run: make -C external/FasterLBLRTM dist"):
        ldd = subprocess.run(["ldd", mf.FAST_LBLRTM], capture_output = True, text = True).stdout
        missing = [line.split()[0] for line in ldd.splitlines() if "not found" in line]
        r.check(not missing, "shared libraries resolve", f"missing libraries: {', '.join(missing)}",
                "rebuild with: make -C external/FasterLBLRTM dist (bundles the gfortran runtime)")
    flags = set(Path("/proc/cpuinfo").read_text().split())
    r.check({"avx2", "fma"} <= flags, "CPU has AVX2 and FMA", "CPU lacks AVX2/FMA: FasterLBLRTM will crash "
            "(Illegal instruction)", "see external/FasterLBLRTM/INSTALL.md, 'Illegal instruction'")

    print("System")
    try:
        with TemporaryDirectory(prefix = "mf-", dir = "/tmp") as short:
            link = Path(short) / "p"
            r.check(len(str(link)) <= 33, "/tmp writable, short link path fits a FITS card",
                    f"{link} is longer than 33 characters", "make /tmp a short, normal path")
    except OSError as error:
        r.fail(f"/tmp not writable: {error}", "MolecFast needs /tmp for a short link to the LBLRTM folder")
    memory, disk = mf.mem_jobs(), mf.disk_jobs(out_dir)
    r.ok(f"{mf.cpus()} CPUs, {mf.lblrtm_threads()} LBLRTM threads per call")
    r.check(memory >= 1, f"memory for {memory} runs at once (~{mf.MEM_PEAK_BYTES // 2 ** 30} GB each)",
            f"less than {mf.MEM_PEAK_BYTES // 2 ** 30} GB memory available", "close other programs", required = False)
    r.check(disk >= 1, f"disk space for {disk} runs at once in {Path(out_dir).resolve()} "
            f"(~{mf.WORK_PEAK_BYTES // 2 ** 30} GB each)",
            f"less than {mf.WORK_PEAK_BYTES // 2 ** 30} GB free in {Path(out_dir).resolve()}",
            "free space or pick another output folder with -o", required = False)
    r.ok(f"auto parallel runs for a large batch: {mf.default_jobs(10 ** 6, out_dir)}")
    return summary(r)


def summary(r):
    print(f"\n{r.failures} failed, {r.warnings} warnings: "
          + ("MolecFast can run." if not r.failures else "fix the FAIL lines above."))
    return r.failures
