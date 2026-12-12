# MolecFast handoff (2026-12-12)

## State
- Molecfit 4.4.4 (telluriccorr 4.3.3) now runs with FasterLBLRTM (`external/FasterLBLRTM/dist/lblrtm`). The ESO install (`~/Software/ESO/reinstall/install`) is unmodified.
- **Milestone 1 (done):** Hen 3-938 X-SHOOTER NIR `ADP.2024-02-29T08:05:55.704` was corrected end to end in 81 s. Output: `data/processed/hen3-938/ADP.2024-02-29T08:05:55.704_corrected.fits`.
- **Milestone 2 (comparison done, tolerance failing):** see Outstanding below.
- Nothing is committed. Working tree: `src/molecfast/molecfit.py` modified, `scripts/validate_lblrtm.py` new, plus this file.
- Python env: `.venv/` (numpy, astropy), gitignored. Independent of Line-Morph.
- GUI not started (deferred until validation is complete).

## Implementation decisions
- **Redirect via `TELLURICCORR_PATH`.** `libtelluriccorr` runs `<TELLURICCORR_PATH>/bin/lblrtm` and `/bin/lnfl`. `make_prefix()` builds a folder of symlinks for this: `lblrtm` → chosen binary, `lnfl` → ESO's lnfl. The default is `build/fasterlblrtm`.
- **33-character limit.** CPL stores `TELLURICCORR_PATH` in a single FITS header card, so values over 33 characters are silently truncated. `molecfit_calctrans` has no path parameter and reads the truncated value back from the model products. `run_molecfit` therefore passes a short `/tmp/mf-XXXX/p` symlink, removed after each run, and raises an error if the path would still be too long. `TELLURICCORR_DATA_PATH` is left at its default for the same reason; a pinned value was truncated.
- `run_molecfit(source, star_id, telluriccorr_path=None)`: `None` uses FasterLBLRTM and `ESO` uses stock.
- `run_recipe` defaults `FASTER_LBLRTM_LAYER_THREADS` and `FASTER_LBLRTM_PLOT_THREADS` to 4, Sarah's measured optimum on 16 threads. Stock LBLRTM ignores them.
- `attach_telluric_data` became `attach_table(product, table, name)`. Products now also carry `BEST_FIT_PARAMETERS`.
- MolecFast stays generic: no Line-Morph paths, line windows or continuum normalisation.

## Validation script
```
.venv/bin/python scripts/validate_lblrtm.py SPECTRUM [--reference CORRECTED.fits] [--tol 1e-3] [--reuse]
```
- Runs stock and fast through a logging `lblrtm` wrapper (`build/validate-*/calls.log`). It asserts that every call resolves to the expected binary and that both `molecfit_model` and `molecfit_calctrans` call it.
- Compares over the full range:
  - wavelength grids (`WAVE`, `lambda`, `mlambda`);
  - `mtrans` over all finite pixels;
  - corrected `SPECTRUM.FLUX`, relative on pixels with T ≥ 0.2 and as |Δ|/median flux on low (0.01–0.2) and opaque (< 0.01) pixels;
  - 100 nm bins, the worst pixels, and `BEST_FIT_PARAMETERS`.
- Invalid pixels are `SPECTRUM.QUAL != 0` or non-finite. `TELLURIC_DATA.qual` is **not** used: it marks pixels left out of the fit (23,326 of 24,750), not bad data.
- The tolerance applies to stock vs fast only. Comparisons against the reference are informational.

## Benchmark (Hen 3-938, `ADP.2024-02-29T08:05:55.704`, full pipeline)
| | Stock | Fast |
|---|---:|---:|
| Wall time | 482.9 s | 82.4 s (**5.86×**) |
| LBLRTM calls (model / calctrans) | 472 / 4 | 424 / 4 |
| Fit iterations | 33 | 31 |
| best χ² | 922087.51 | 922063.37 |

- Executable check passed for both runs.
- The reference file (Line-Morph `_corrected.fits`) is reproduced **exactly** by stock: Δ = 0 everywhere and identical χ².
- Fast vs stock:

| Quantity | Result |
|---|---|
| Wavelength grids | Identical, except `mlambda` at 1.2e-8 µm (from the fitted wavelength solution) |
| Transmission | max\|Δ\| 1.93e-3, rms 2.6e-4; 82 px ≥ 1e-3, all 1200–1600 nm (H₂O bands) |
| Flux, T ≥ 0.2 | median relative 2.9e-5, 99th percentile 2.8e-3 |
| Flux, low T | median 4.1e-3, max 3.4e-2 |
| Flux, opaque | max 1.1e-2 |
| H₂O column | −0.2% (4.5σ) |

- Isolation test: `molecfit_calctrans` run on **one fixed** set of fit parameters with each binary differs by max\|Δmtrans\| **3.4e-5** (rms 1.2e-6).

## Outstanding
1. **Stock vs fast fails the 1e-3 transmission tolerance end to end** (1.93e-3). The cause is the fit stopping at a slightly different point (different iteration path, H₂O column −0.2%). LBLRTM itself agrees to 3.4e-5 when the fit parameters are fixed. The tolerance stays provisional and has not been loosened. Pending decision: apply 1e-3 to the fixed-parameter test (passes) and keep the end-to-end numbers as a report, or keep it end to end (fails).
2. Run-to-run spread of the fit with the *same* binary has not been measured. Without it, we cannot tell whether 1.9e-3 is within normal fit noise.
3. The fixed-parameter isolation was a one-off; it is not in `validate_lblrtm.py` and its outputs are not saved.
4. Only one observation has been validated.

## Next steps
1. Decide which test the tolerance applies to (Outstanding 1).
2. Add the fixed-parameter calctrans comparison to `validate_lblrtm.py`. To run calctrans on copied model products, set `ESO DRS MF PARAM TELLURICCORR_PATH` and `TELLURICCORR_DATA_PATH` to short symlinks of at most 33 characters each; long values get CONTINUE cards that CPL cannot read.
3. Measure repeat-run spread for stock (two or more runs) to set a meaningful end-to-end threshold.
4. Validate a second spectrum (e.g. `ADP.2024-02-26T08:39:17.616`).
5. Commit on `development`.
6. GUI only after scientific validation is signed off.
