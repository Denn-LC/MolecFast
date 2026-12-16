import argparse
import sys
import time


def main():
    ap = argparse.ArgumentParser(prog = "molecfast", description = "Telluric-correct X-shooter VIS/NIR spectra with Molecfit + FasterLBLRTM.")
    ap.add_argument("spectra", nargs = "+", help = "input FITS spectra")
    ap.add_argument("-o", "--output", required = True, help = "folder for <name>_corrected.fits")
    ap.add_argument("-j", "--jobs", type = int, help = "spectra processed at once (default: auto from CPUs, memory and disk)")
    ap.add_argument("--standard", help = "telluric standard star (same arm) to fit the model on; "
                                         "its transmission then corrects every spectrum")
    args = ap.parse_args()
    # after parsing, so --help works without an ESO install
    from molecfast.molecfit import cpus, default_jobs, lblrtm_threads, run_many

    jobs = args.jobs or default_jobs(len(args.spectra), args.output)
    print(f"{len(args.spectra)} spectra, {jobs} at a time, {lblrtm_threads()} LBLRTM threads each ({cpus()} CPUs)")
    start = time.perf_counter()
    results = run_many(args.spectra, args.output, jobs, standard = args.standard)
    failed = 0
    for source, result in results.items():
        if isinstance(result, Exception):
            failed += 1
            print(f"FAILED {source}: {result}", file = sys.stderr)
        else:
            print(f"ok     {source} -> {result}")
    print(f"{len(results) - failed} done, {failed} failed in {time.perf_counter() - start:.0f} s")
    sys.exit(1 if failed else 0)
