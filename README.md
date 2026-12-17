# MolecFast

A faster, easier to use Molecfit. MolecFast runs ESO's
[Molecfit](https://www.eso.org/sci/software/pipelines/skytools/molecfit) telluric correction with
**FasterLBLRTM** in place of the stock LBLRTM: about 4–5× faster end to end on X-shooter NIR,
with the same results as stock Molecfit (max transmission difference ~1e-8 at identical fit
parameters). See [Benchmarks](#benchmarks) for what was measured and its limits.

Status: development release, for testing.

Supported input: X-shooter VIS and NIR 1D spectra (ESO Phase 3 / IDP format).

## Credits

- **FasterLBLRTM** by Sarah — <https://github.com/SeamusMullan/FasterLBLRTM>. MolecFast depends
  on it (included as a git submodule in `external/FasterLBLRTM`); all of the speed-up is theirs.
- **Molecfit** by ESO (Smette et al. 2015, Kausch et al. 2015).
- **LBLRTM** by Atmospheric and Environmental Research (AER). FasterLBLRTM is derived from it
  and is for research use only; see `external/FasterLBLRTM/LICENSE-AER.md`.

MolecFast's own code is MIT licensed (`LICENSE`). That does not extend to its dependencies: the
FasterLBLRTM build it runs is research use only (no commercial use, keep AER's notice), and
Molecfit is ESO's, under its own licence. Cite Molecfit and credit FasterLBLRTM and AER in work
that uses MolecFast.

## Install

Needs Linux on x86-64 with AVX2 and FMA (any CPU from about 2013 on), an ESO Molecfit 4.4.x
install (`esorex`), `gfortran` 10+, `make` and [uv](https://docs.astral.sh/uv/).

Until the development release is merged into `main`, install from the `development` branch:

```sh
git clone --recursive --branch development https://github.com/Denn-LC/MolecFast
cd MolecFast
make -C external/FasterLBLRTM dist     # builds external/FasterLBLRTM/dist/lblrtm
uv sync                                # CLI; add --extra gui for the GUI
uv run molecfast --doctor              # checks everything below and says how to fix it
```

Run MolecFast from this folder (`uv run ...`): it finds its Molecfit configuration and
FasterLBLRTM inside the clone, so installing it elsewhere as a package does not work yet.

FasterLBLRTM was validated with molecfit 4.4.4's line database `aer_v_3.8.1.2`. `--doctor` warns
if yours differs; then run the validation below on one of your spectra before trusting results.

MolecFast finds the ESO install from the `esorex` on your `PATH`. If `esorex` is not on your
`PATH`, set the install prefix (the folder holding `bin/esorex`):

```sh
export ESO_ROOT=$HOME/eso/install
```

The ESO install is never modified.

## Use

```sh
uv run molecfast spectra/*.fits -o corrected/
```

Each input gives `corrected/<name>_corrected.fits`: the Molecfit-corrected spectrum (`SPECTRUM`)
plus these tables:

| Extension | Contents |
|---|---|
| `TELLURIC_DATA` | model transmission `mtrans` and corrected flux `cflux` per pixel |
| `BEST_FIT_PARAMETERS` | fitted values and uncertainties, χ², molecular columns |
| `BEST_FIT_MODEL` | the fitted spectrum and best-fit model per pixel |
| `MOLECFAST_PARAMETERS` | every recipe parameter and input file the result was made with |

Molecfit's tables give wavelengths in vacuum; their rows match the input pixels one to one.
If a spectrum fails, the others still run and its Molecfit logs are kept as
`corrected/<name>.failed.log`. Progress is printed as each spectrum finishes (done/total,
elapsed, estimated time left, failures).

Existing outputs are never replaced unless you pass `--overwrite`. Inputs with the same file
name (e.g. from different folders) would write the same output, so such a batch is refused
before anything runs: use separate output folders. A `<name>_corrected.fits.lock` file marks an
output being written; one left by a crashed run can be deleted.

`--standard std.fits` fits the telluric model on a standard star (same arm) and applies its
transmission to every spectrum.

Threads and parallel runs are chosen from your machine's CPUs, memory and free disk space; no
setup needed. `-j N` forces N spectra at a time. Each run needs about 10 GB of scratch space
in the output folder while it runs (Molecfit keeps its LBLRTM files until the end).

## GUI

```sh
uv sync --extra gui
uv run molecfast-gui spectra/*.fits -o corrected/
```

One window replaces ESO Reflex's molecfit model, calctrans and correct windows:

- **Plot:** input spectrum, best-fit model, fitted continuum, corrected spectrum, residuals,
  transmission, and the ESO atlas absorption of each molecule.
- **Regions:** choose a kind under *Drag on plot adds* and left-drag on the spectrum to add
  include, exclude or pixel-exclusion regions. Drag a region to move or resize it; right-click
  it to delete it. Regions are also listed, editable, in *Fit setup*, which can suggest include
  regions from the ESO atlas.
- **Parameters:**
  - *Fit setup*: molecules (include / fit / starting column), continuum, wavelength correction,
    resolution kernel and telescope background.
  - *All parameters*: every parameter of all three recipes, read from your esorex with its
    description. Changed values are shown in bold.
- **Starting points:** *Reset to defaults*, *Start from best fit*, *Parameters of last run*,
  *Copy to…* (same arm or same object), and *Save…* / *Load…* as JSON.
- **Runs:** run selected or all spectra in parallel with FasterLBLRTM, or with stock LBLRTM to
  cross-check. Right-click a spectrum to fit its model on a standard star, or to see why a run
  failed.
- **Results:** χ², H₂O column and every best-fit parameter with its uncertainty, ready to copy.
- **Plots:** *Export plot…* saves the three panels as vector PDF or PNG. The residual panel
  shows the 1st–99th percentile range and says how many points are off-scale; *Display › Full
  residual range* shows all. Replacing existing outputs asks first.

## Validate against stock LBLRTM

```sh
uv run scripts/validate_lblrtm.py spectrum.fits [--reference earlier_corrected.fits]
```

Runs the spectrum through stock Molecfit and through MolecFast, checks which LBLRTM binary each
run really used, and reports transmission, corrected-flux and wavelength-grid differences over
the full spectrum (invalid and near-opaque pixels reported separately), the fit parameters and
the run times. It fails if, stock vs fast:

- either run called an LBLRTM other than its own;
- the input wavelength grids or pixel masks (QUAL, finite transmission, finite corrected flux)
  differ;
- the transmission differs by `--tol` (1e-3) or more anywhere, end to end or at identical fit
  parameters;
- the 99th percentile of the relative corrected-flux difference, on valid pixels with stock
  transmission ≥ 0.2, is `--flux-tol` (1e-3) or more, or there are no such pixels. Flux near
  zero is compared against a floor of 1e-3 × the median flux, so it cannot inflate the ratio.

Both tolerances are provisional regression thresholds, not physical accuracy limits. The fitted
wavelength solution (`lambda`, `mlambda`) and the largest flux differences with their
wavelengths are reported but not gated.

## Benchmarks

Measured on one machine (12 CPUs, 31 GB, Linux), molecfit 4.4.4, FasterLBLRTM `main` (IEEE-exact
build), one spectrum at a time unless stated:

| Data | Stock | MolecFast | Speed-up | max\|ΔT\| end to end | at fixed fit |
|---|---:|---:|---:|---:|---:|
| X-shooter NIR, 7 spectra (4 objects) | | | 4.3–5.2× | ≤ 1.8e-4 | ≤ 6.1e-9 |
| X-shooter VIS, Hen 3-938, 1 spectrum | 56 s | 38 s | 1.5× | 7.2e-9 | 5.3e-9 |

- Batch: the same 7 NIR spectra took 700 s at 4 in parallel × 3 threads, bit-identical to
  one at a time.
- The end-to-end differences come from the fit taking a different path (one NIR spectrum needed
  one iteration fewer); at identical fit parameters LBLRTM itself agrees to ~1e-8.
- VIS gains less because LBLRTM is a smaller share of a VIS run (few, short O₂/H₂O ranges).
- Limits: one machine, X-shooter only, VIS on a single spectrum, one molecfit and line database
  version. Speed depends on CPU and disk; re-measure with `scripts/validate_lblrtm.py` before
  quoting numbers for your setup.
