# MolecFast

A faster, easier to use Molecfit. MolecFast runs ESO's
[Molecfit](https://www.eso.org/sci/software/pipelines/skytools/molecfit) telluric correction with
**FasterLBLRTM** in place of the stock LBLRTM: about 4–5× faster end to end, with the same
results as stock Molecfit (max transmission difference ~1e-8 at identical fit parameters).

Supported input: X-shooter VIS and NIR 1D spectra (ESO Phase 3 / IDP format).

## Credits

- **FasterLBLRTM** by Sarah — <https://github.com/SeamusMullan/FasterLBLRTM>. MolecFast depends
  on it (included as a git submodule in `external/FasterLBLRTM`); all of the speed-up is theirs.
- **Molecfit** by ESO (Smette et al. 2015, Kausch et al. 2015).
- **LBLRTM** by Atmospheric and Environmental Research (AER). FasterLBLRTM is derived from it
  and is for research use only; see `external/FasterLBLRTM/LICENSE-AER.md`.

## Install

Needs Linux, an ESO Molecfit 4.4.x install (`esorex`), `gfortran` and
[uv](https://docs.astral.sh/uv/).

```sh
git clone --recursive https://github.com/Denn-LC/MolecFast
cd MolecFast
make -C external/FasterLBLRTM dist     # builds external/FasterLBLRTM/dist/lblrtm
uv sync
```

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
`corrected/<name>.failed.log`.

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

## Validate against stock LBLRTM

```sh
uv run scripts/validate_lblrtm.py spectrum.fits [--reference earlier_corrected.fits]
```

Runs the spectrum through stock Molecfit and through MolecFast, checks which LBLRTM binary each
run really used, and reports transmission, corrected-flux and wavelength-grid differences over
the full spectrum (invalid and near-opaque pixels reported separately), the fit parameters and
the run times. It exits non-zero if the two differ by more than `--tol` (default 1e-3) in
transmission.
