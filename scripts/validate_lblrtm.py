#!/usr/bin/env python3
"""Run molecfit with stock LBLRTM and FasterLBLRTM on one spectrum and compare them over the full range.

usage: uv run scripts/validate_lblrtm.py SPECTRUM [--out DIR] [--reference CORRECTED.fits] [--tol 1e-3]
                                          [--flux-tol 1e-3] [--reuse]
Exits non-zero if, stock vs fast:
  - an executable check fails (each run must have called only its own lblrtm);
  - input wavelength grids or pixel masks (QUAL, finite transmission, finite corrected flux) differ;
  - max|d mtrans| >= tol, end to end or with calctrans rerun on stock's fixed fit parameters
    (isolates LBLRTM from fit convergence);
  - the 99th percentile of |d flux| / |flux| on valid pixels with stock T >= 0.2 is >= flux-tol,
    or there are no such pixels. Both tolerances are provisional regression thresholds.
The fitted wavelength solution (TELLURIC_DATA lambda/mlambda) is reported, not gated.
"""
import argparse
import shutil
import sys
import time
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy.io import fits

from molecfast.molecfit import (ESO, FAST_LBLRTM, MODEL_PRODUCTS, ROOT, make_prefix,
                                run_calctrans, run_molecfit, short_prefix)

MODELS = ROOT / "build/validate-model"  # stock's model products, one folder per spectrum

# Logs the resolved binary and the calling molecfit recipe (from the esorex ancestor), then runs it.
WRAPPER = """#!/bin/sh
p=$$; r=unknown
while [ "$p" -gt 1 ]; do
  c=$(tr '\\0' ' ' < /proc/$p/cmdline 2>/dev/null)
  case "$c" in *esorex*molecfit_*) r=$(printf '%s\\n' "$c" | grep -o 'molecfit_[a-z]*' | tail -n 1); break;; esac
  p=$(awk '{{print $4}}' /proc/$p/stat)
done
echo "$(readlink -f '{target}') $r" >> '{log}'
exec '{target}' "$@"
"""


def traced_prefix(label, target):
    prefix = make_prefix(ROOT / f"build/validate-{label}", target)
    log = prefix / "calls.log"
    log.unlink(missing_ok = True)
    wrapper = prefix / "bin/lblrtm"
    wrapper.unlink()
    wrapper.write_text(WRAPPER.format(target = Path(target).resolve(), log = log))
    wrapper.chmod(0o755)
    return prefix, log


def check_calls(label, log, expected, recipes_needed = ("molecfit_model", "molecfit_calctrans")):
    calls = [line.split() for line in log.read_text().splitlines()] if log.exists() else []
    binaries = Counter(b for b, _ in calls)
    recipes = Counter(r for _, r in calls)
    print(f"[{label}] lblrtm calls: {dict(recipes)}  binaries: {dict(binaries)}")
    errors = []
    if set(binaries) != {str(Path(expected).resolve())}:
        errors.append(f"{label}: expected only {expected}, got {dict(binaries)}")
    for recipe in recipes_needed:
        if not recipes[recipe]:
            errors.append(f"{label}: no lblrtm calls from {recipe}")
    if recipes["unknown"]:
        errors.append(f"{label}: {recipes['unknown']} calls not attributed to a recipe")
    return errors


def fixed_calctrans(source, label, target, model):
    """Rerun calctrans on stock's saved model products with target as lblrtm; returns mtrans and check errors."""
    prefix, log = traced_prefix(f"fixed-{label}", target)
    with TemporaryDirectory(dir = ROOT / "build") as folder, TemporaryDirectory(prefix = "mf-", dir = "/tmp") as short:
        work, link = Path(folder), short_prefix(prefix, short)
        for name in MODEL_PRODUCTS:
            shutil.copy(model / f"{name}.fits", work)
            with fits.open(work / f"{name}.fits", mode = "update") as hdus:
                for hdu in hdus:
                    if "ESO DRS MF PARAM TELLURICCORR_PATH" in hdu.header:
                        hdu.header["ESO DRS MF PARAM TELLURICCORR_PATH"] = str(link)
        run_calctrans(Path(source).resolve(), work)
        mtrans = np.array(fits.getdata(work / "TELLURIC_DATA.fits")["mtrans"], float)
    return mtrans, check_calls(f"fixed-{label}", log, target, ("molecfit_calctrans",))


def load(path):
    with fits.open(path) as h:
        s, t = h["SPECTRUM"].data, h["TELLURIC_DATA"].data
        d = {
            "wave": np.array(s["WAVE"][0], float),
            "flux": np.array(s["FLUX"][0], float),
            "qual": np.array(s["QUAL"][0]),
            "lambda": np.array(t["lambda"], float),
            "mlambda": np.array(t["mlambda"], float),
            "mtrans": np.array(t["mtrans"], float),
        }
        d["fit"] = {p: (v, u) for p, v, u in h["BEST_FIT_PARAMETERS"].data} if "BEST_FIT_PARAMETERS" in h else {}
    return d


def stats(x):
    return (np.nanmax(x), np.sqrt(np.nanmean(x ** 2)), np.nanmedian(x), np.nanpercentile(x, 99)) if x.size else (np.nan,) * 4


def where(a, mask, limit = 5):
    """Wavelengths (nm) of the first pixels in mask, for messages."""
    return ", ".join(f"{w:.3f}" for w in a["wave"][mask][:limit]) + (" ..." if mask.sum() > limit else "")


def compare(name, a, b, tol, flux_tol, detail = True):
    """a is the baseline (its transmission defines the masks). Returns (max|d mtrans|, errors); the
    caller decides whether the errors count (they do for stock vs fast, not for the reference)."""
    print(f"\n=== {name} ===")
    errors = []
    if a["wave"].shape != b["wave"].shape or not np.array_equal(a["wave"], b["wave"]):
        print("input wavelength grids DIFFER: not the same spectrum or not the same pixels; no pixel comparison")
        return np.inf, ["input wavelength grids differ"]
    print("input wavelength grid : identical")
    # fitted wavelength solution (TELLURIC_DATA lambda/mlambda): reported, not gated
    for key in ("lambda", "mlambda"):
        if a[key].shape != b[key].shape:
            errors.append(f"{key}: {a[key].shape} vs {b[key].shape} rows")
            print(f"fitted {key:8s}: row count DIFFERS {a[key].shape} vs {b[key].shape}")
        else:
            d = np.abs(a[key] - b[key])
            print(f"fitted {key:8s}: " + ("identical" if np.array_equal(a[key], b[key])
                                         else f"max|d|={np.nanmax(d):.3e} um at {a['wave'][np.nanargmax(d)]:.3f} nm"))
    if a["mtrans"].shape != a["wave"].shape or b["mtrans"].shape != b["wave"].shape:
        print("transmission rows do not match the spectrum pixels, cannot compare pixels")
        return np.inf, errors + ["transmission rows do not match the spectrum pixels"]

    # the same pixels must be good in both: a pixel NaN in one run only is a difference, not a skip
    for what, ma, mb in (("QUAL", a["qual"] == 0, b["qual"] == 0),
                         ("finite mtrans", np.isfinite(a["mtrans"]), np.isfinite(b["mtrans"])),
                         ("finite corrected flux", np.isfinite(a["flux"]), np.isfinite(b["flux"]))):
        differ = ma != mb
        if differ.any():
            errors.append(f"pixel masks differ: {what} in {differ.sum()} pixels (nm {where(a, differ)})")
            print(f"mask {what}: DIFFERS in {differ.sum()} pixels at nm {where(a, differ)}")

    T = a["mtrans"]
    dm = np.abs(T - b["mtrans"])
    finite_t = np.isfinite(dm)
    valid = finite_t & (a["qual"] == 0) & (b["qual"] == 0) & np.isfinite(a["flux"]) & np.isfinite(b["flux"])
    usable, low, opaque = valid & (T >= 0.2), valid & (T >= 0.01) & (T < 0.2), valid & (T < 0.01)
    scale = np.nanmedian(np.abs(a["flux"][valid])) if valid.any() else np.nan
    df = np.abs(a["flux"] - b["flux"])
    # relative difference with the baseline flux floored at 1e-3 x its median: zero or near-zero flux
    # cannot blow the ratio up, and those pixels are still compared (against the floor), not dropped
    floor = 1e-3 * scale
    with np.errstate(invalid = "ignore"):
        rel = df / np.maximum(np.abs(a["flux"]), floor)

    print(f"pixels: {T.size}  finite mtrans: {finite_t.sum()}  valid (QUAL=0, finite flux): {valid.sum()}  "
          f"usable T>=0.2: {usable.sum()}  low 0.01-0.2: {low.sum()}  opaque <0.01: {opaque.sum()}")
    max_dt, rms, _, _ = stats(dm[finite_t])
    print(f"mtrans all finite px : max|d|={max_dt:.3e} rms={rms:.3e}  n>{tol:g}: {(dm[finite_t] >= tol).sum()}")
    mxv, rmsv, _, _ = stats(dm[valid])
    print(f"mtrans valid px      : max|d|={mxv:.3e} rms={rmsv:.3e}")
    if usable.any():
        m, _, med, p99 = stats(rel[usable])
        worst = np.flatnonzero(usable)[np.argmax(rel[usable])]
        floored = (usable & (np.abs(a["flux"]) < floor)).sum()
        print(f"flux usable (rel)    : median={med:.2e} p99={p99:.2e} (limit {flux_tol:g}) max={m:.2e} "
              f"at {a['wave'][worst]:.3f} nm  ({floored} px with |flux| below the 1e-3 x median floor)")
        if not p99 < flux_tol:
            errors.append(f"corrected flux p99 |rel d| = {p99:.3e} >= {flux_tol:g} on T>=0.2 pixels")
    else:
        errors.append("no usable pixels (valid, T>=0.2) to compare corrected flux on")
        print("flux usable (rel)    : NO usable pixels")
    if valid.any():
        worst = np.flatnonzero(valid)[np.argmax(df[valid])]
        print(f"flux valid |d| max   : {df[worst]:.3e} ({df[worst] / scale:.2e} x median|flux|) at "
              f"{a['wave'][worst]:.3f} nm, T={T[worst]:.4f}")
    for lbl, mask in (("low", low), ("opaque", opaque)):
        m, _, med, p99 = stats(df[mask] / scale)
        print(f"flux {lbl:6s} (|d|/med|f|): median={med:.2e} p99={p99:.2e} max={m:.2e}")

    if detail:
        print(f"\n{'nm':>11s} {'n_valid':>7s} {'n_usable':>8s} {'max|dT|':>9s} {'rms dT':>9s} {'rel dF med':>10s} {'rel dF p99':>10s} {'n>tol':>5s}")
        edges = np.arange(np.floor(a["wave"].min() / 100) * 100, a["wave"].max() + 100, 100)
        for lo, hi in zip(edges[:-1], edges[1:]):
            inb = (a["wave"] >= lo) & (a["wave"] < hi)
            mx, rms, _, _ = stats(dm[inb & finite_t])
            _, _, med, p99 = stats(rel[inb & usable])
            print(f"{lo:5.0f}-{hi:5.0f} {(inb & valid).sum():7d} {(inb & usable).sum():8d} {mx:9.2e} {rms:9.2e} "
                  f"{med:10.2e} {p99:10.2e} {(dm[inb & finite_t] >= tol).sum():5d}")
        worst = np.argsort(np.where(finite_t, dm, -1))[::-1][:10]
        print("\nworst pixels by |d mtrans|:  nm  T_a  T_b  |dT|  QUAL")
        for i in worst:
            print(f"  {a['wave'][i]:9.3f} {T[i]:.5f} {b['mtrans'][i]:.5f} {dm[i]:.2e} {a['qual'][i]}")

        keys = [k for k in a["fit"] if k in b["fit"]]
        if keys:
            print(f"\n{'parameter':28s} {'a':>16s} {'b':>16s} {'d':>11s} {'d/sigma':>8s}")
            for k in keys:
                (va, ua), (vb, _) = a["fit"][k], b["fit"][k]
                sig = f"{(vb - va) / ua:8.2f}" if ua else ""
                print(f"{k:28s} {va:16.8g} {vb:16.8g} {vb - va:11.3e} {sig}")
    return max_dt, errors


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("spectrum", type = Path)
    ap.add_argument("--reference", type = Path)
    ap.add_argument("--tol", type = float, default = 1e-3, help = "max |d transmission| (provisional)")
    ap.add_argument("--flux-tol", type = float, default = 1e-3,
                    help = "p99 |relative d corrected flux| on T>=0.2 pixels (provisional regression threshold)")
    ap.add_argument("--out", type = Path, default = Path("validation"), help = "output folder (stock/ and fast/ inside)")
    ap.add_argument("--reuse", action = "store_true", help = "compare existing products, skip molecfit runs")
    args = ap.parse_args()

    products, times, errors = {}, {}, []
    model = MODELS / args.spectrum.stem
    for label, target in (("stock", ESO / "bin/lblrtm"), ("fast", FAST_LBLRTM)):
        if args.reuse:
            products[label] = args.out / label / f"{args.spectrum.stem}_corrected.fits"
            continue
        prefix, log = traced_prefix(label, target)
        start = time.perf_counter()
        products[label] = run_molecfit(args.spectrum, args.out / label, prefix, overwrite = True,
                                       keep = model if label == "stock" else None)
        times[label] = time.perf_counter() - start
        print(f"[{label}] wall time {times[label]:.1f} s -> {products[label]}")
        errors += check_calls(label, log, target)
    if times:
        print(f"speed-up stock/fast: {times['stock'] / times['fast']:.2f}x")

    stock, fast = load(products["stock"]), load(products["fast"])
    max_dt, errs = compare("stock vs fast (tolerances apply)", stock, fast, args.tol, args.flux_tol)
    errors += errs

    print("\n=== stock vs fast, calctrans on stock's fixed fit parameters (tolerance applies) ===")
    if model.exists():
        fixed = {}
        for label, target in (("stock", ESO / "bin/lblrtm"), ("fast", FAST_LBLRTM)):
            fixed[label], errs = fixed_calctrans(args.spectrum, label, target, model)
            errors += errs
        # without this the check could run on another spectrum's or an older run's model
        reproduces = np.array_equal(fixed["stock"], stock["mtrans"], equal_nan = True)
        print(f"stock fixed rerun reproduces stock product: {reproduces}")
        if not reproduces:
            errors.append(f"fixed-parameter check invalid: stock rerun on {model} does not reproduce the stock product")
        if fixed["stock"].shape != fixed["fast"].shape:
            errors.append("fixed-parameter transmissions have different lengths")
        else:
            differ = np.isfinite(fixed["stock"]) != np.isfinite(fixed["fast"])
            if differ.any():
                errors.append(f"fixed-parameter transmissions are finite in different pixels ({differ.sum()})")
            d = np.abs(fixed["stock"] - fixed["fast"])
            max_fixed = np.nanmax(d)
            print(f"mtrans: max|d|={max_fixed:.3e} rms={np.sqrt(np.nanmean(d ** 2)):.3e}  "
                  f"n>={args.tol:g}: {(d >= args.tol).sum()}  finite in one only: {differ.sum()}")
            if not max_fixed < args.tol:
                errors.append(f"fixed-parameter stock vs fast max|d mtrans| = {max_fixed:.3e} >= tol {args.tol:g}")
    else:
        errors.append(f"fixed-parameter check not run: {model} missing (run once without --reuse)")

    if args.reference:
        print("\n######## reference comparisons (informational, no tolerance) ########")
        ref = load(args.reference)
        for label, run in (("stock", stock), ("fast", fast)):
            compare(f"reference vs {label}", ref, run, args.tol, args.flux_tol, detail = False)
            if "best_chi2" in ref["fit"] and "best_chi2" in run["fit"]:
                print(f"best_chi2: reference {ref['fit']['best_chi2'][0]:.5f}  {label} {run['fit']['best_chi2'][0]:.5f}")

    if not max_dt < args.tol:
        errors.append(f"end-to-end stock vs fast max|d mtrans| = {max_dt:.3e} >= tol {args.tol:g}")
    print("\nRESULT:", "PASS" if not errors else "FAIL\n  " + "\n  ".join(errors))
    sys.exit(bool(errors))


if __name__ == "__main__":
    main()
