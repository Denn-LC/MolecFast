import argparse
import sys
import time


def clock(seconds):
    return f"{seconds // 60:.0f}m{seconds % 60:02.0f}s"


def main():
    ap = argparse.ArgumentParser(prog = "molecfast", description = "Telluric-correct X-shooter VIS/NIR spectra with Molecfit + FasterLBLRTM.")
    ap.add_argument("spectra", nargs = "*", help = "input FITS spectra")
    ap.add_argument("-o", "--output", help = "folder for <name>_corrected.fits")
    ap.add_argument("-j", "--jobs", type = int, help = "spectra processed at once (default: auto from CPUs, memory and disk)")
    ap.add_argument("--standard", help = "telluric standard star (same arm) to fit the model on; "
                                         "its transmission then corrects every spectrum")
    ap.add_argument("--overwrite", action = "store_true", help = "replace existing <name>_corrected.fits")
    ap.add_argument("--doctor", action = "store_true", help = "check the installation and resources, then exit")
    args = ap.parse_args()
    if args.doctor:
        from molecfast.doctor import doctor
        sys.exit(1 if doctor(args.output or ".") else 0)
    if not args.spectra or not args.output:
        ap.error("give spectra and -o/--output (or --doctor)")
    # after parsing, so --help works without an ESO install
    from molecfast.molecfit import cpus, default_jobs, lblrtm_threads, run_many

    total = len(args.spectra)
    jobs = args.jobs or default_jobs(total, args.output)
    print(f"{total} spectra, {jobs} at a time, {lblrtm_threads()} LBLRTM threads each ({cpus()} CPUs)", flush = True)
    start = time.perf_counter()
    done, failed = 0, 0

    def report(source, result):
        nonlocal done, failed
        done += 1
        failed += isinstance(result, Exception)
        elapsed = time.perf_counter() - start
        ok = done - failed
        # shortcut: average time per successful run so far (instant failures would skew it);
        # rough while few have finished or VIS and NIR are mixed
        left = f" · ~{clock(elapsed / ok * (total - done))} left" if ok and done < total else ""
        status = f"FAILED {source.name}: {result}" if isinstance(result, Exception) else f"ok {source.name}"
        print(f"[{done}/{total}] {status} · elapsed {clock(elapsed)}{left} · {failed} failed",
              file = sys.stderr if isinstance(result, Exception) else sys.stdout, flush = True)

    try:
        run_many(args.spectra, args.output, jobs, on_done = report, standard = args.standard,
                 overwrite = args.overwrite)
    except ValueError as error:  # inputs that would write the same output
        sys.exit(f"error: {error}")
    print(f"{done - failed} done, {failed} failed in {clock(time.perf_counter() - start)}, output in {args.output}")
    sys.exit(1 if failed else 0)
