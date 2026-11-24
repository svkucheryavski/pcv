# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Procrustes Cross-Validation (PCV) — a validation method for chemometric models (PCA/SIMCA/PCR/PLS) that generates synthetic pseudo-validation datasets (PV-sets). Multi-language implementations: **R**, **Python**, **JavaScript**, and **MATLAB**, each independent but following the same algorithmic structure. From version 1.3.0, R, Python and MATLAB (not JavaScript) also have PCV for three-way data (see *Three-way methods* below).

Package names differ by language: R=`pcv`, Python=`prcv` (on PyPI), JavaScript=`pcv` (on npm).

Primary citation: Kucheryavskiy et al. (2023), Analytica Chimica Acta, 1255. DOI: 10.1016/j.aca.2023.341096

Three-way methods are described in: S. Kucheryavskiy, *Procrustes cross-validation for three-way data* (submitted). Cite it exactly like this until it is published.

## Build and Test Commands

### R
```bash
# Run all tests (from repo root)
cd R && Rscript -e 'testthat::test_dir("tests/testthat")'

# Run all tests with a summary (as used during the three-way work)
cd R && Rscript -e 'r <- as.data.frame(testthat::test_local(".", reporter = "silent", stop_on_failure = FALSE)); cat("failed:", sum(r$failed), "errors:", sum(r$error), "passed:", sum(r$passed), "\n")'

# Regenerate man/ after changing roxygen comments
cd R && Rscript -e 'roxygen2::roxygenise()'

# CRAN check of a built tarball (local TeX Live "basic" lacks inconsolata/courier fonts,
# so the PDF manual step fails locally; that is not a package problem)
cd .releases && R CMD build ../R && R CMD check --as-cran pcv_<version>.tar.gz

# Check package
R CMD check R/

# Build package
R CMD build R/
```

### Python
```bash
# Run all tests (from Python/ directory)
cd Python && python -m pytest tests/

# Run a single test file
cd Python && python -m pytest tests/test_pcvpca.py

# Build package (uses hatchling)
cd Python && python -m build
```
Dependencies: `numpy`, `scipy`. Build system: `hatchling`. Use the virtual environment in `Python/.venv` (it has pytest, build and twine). Built files go to `Python/dist/`, which is tracked in git; check them with `twine check dist/prcv-<version>*`.

### MATLAB
MATLAB is not installed locally. Tests run in MATLAB Online (R2026b) after the user pushes the branch:
```matlab
pull(gitrepo)   % in the cloned pcv folder, on the right branch
cd MATLAB
results = runtests({'pcv3wTest','pcvpcaTest','pcvpcrTest','pcvplsTest'}); table(results)
```
The toolbox file is built there with `MATLAB/buildtoolbox.m` (GUID and version inside; File Exchange requires `UseLicenseBSD = true`). Package code must run on R2017a; tests may use newer functions.

### Private Juices tests
Three-way tests on the private Juices dataset run only when the environment variable `PCV_JUICES` points to `juices.csv` (kept outside this repo). Without it they are skipped (MATLAB shows them as "Incomplete"). Example: `PCV_JUICES=/path/to/juices.csv python -m pytest tests/test_pcv3w.py`.

### JavaScript
```bash
# Run tests (from Javascript/ directory)
cd Javascript && npm test
```
Test framework: Mocha + Chai. Depends on `mdatools` library.

## Architecture

### Algorithm Structure

All language implementations follow the same pattern:

1. **`pcvpca(X, ncomp, ...)`** — PCV for PCA models (no response variable Y)
2. **`pcvpcr(X, Y, ncomp, ...)`** — PCV for Principal Component Regression
3. **`pcvpls(X, Y, ncomp, ...)`** — PCV for Partial Least Squares regression
4. **`pcvreg(X, Y, ncomp, funlist, ...)`** — Generic regression wrapper used by pcvpcr/pcvpls

The `pcvreg` function accepts a `funlist` dictionary of callbacks (`get_globalmodel`, `get_localmodel`, `get_xpvhat`, `get_qk`) that encapsulate method-specific operations. This makes it extensible to new regression methods without changing the core PCV loop.

### CV Scope Parameter

- **`"global"` (default):** All local models use globally computed mean/std for centering/scaling. Gives strict Procrustes property.
- **`"local"`:** Each local set is autoscaled independently. More realistic variance but Procrustes rules hold only approximately. Experimental — use with caution.

### Cross-validation Split Types

- `"loo"` — Leave-one-out
- `"ven"` — Venetian blinds (systematic)
- `"rand"` — Random splits

### Reference-Based Testing

Tests compare outputs against pre-computed reference values stored in `.tests/` at the repo root:
- `.tests/data/corn.csv` — Test dataset
- `.tests/pcvpca/`, `.tests/pcvpcr/`, `.tests/pcvpls/` — Reference CSV files generated from R

Reference files are named: `{metric}-{ncomp}-{SCALE}-{cv_type}{nseg}.csv`

Tests iterate over combinations of: ncomp=[1,10,20,30], cv=[loo, ven4, ven10], scale=[TRUE,FALSE].

Three-way (HSV) references:
- `.tests/data/sim3w-20x8x6.csv` — simulated 20 x 8 x 6 array, stored unfolded as 20 x 48 (mode 2 runs fastest)
- `.tests/pcv3whsv/` — files `{Xpv,align,Q,H}-{R2}x{R3}-{CENTER}-{scale}-{align}-{cv}.csv`: PV-set with canonical orthogonal part (unfolded), matching table (segment, mode, component, local column, cosine), and q/h of the PV-set on the global HO-SVD model (h with pseudo-inverse, singular values below sqrt(eps)*max ignored)
- Generated by `R/tests/testthat/test-pcv3w.R` when `PCV_SAVE_REFS=TRUE`; FU and BU need no files (they must equal `pcvpca` on the unfolded data / each block)
- Juices data (private) must never go into `.tests/` or the repo; its R test runs only when `PCV_JUICES` points to the file

**Important:** Python tests must be run from the `Python/` directory because they use relative paths (`../.tests/`) to find reference data.

### Three-way methods (version 1.3.0)

Three methods, same names in R, Python and MATLAB:

- **`pcv3wfu`** — full unfolding: I x J x K array unfolded to I x (J*K) and passed to `pcvpca` (global CV scope).
- **`pcv3wbu`** — block unfolding: `pcvpca` on each block along mode 2 or 3, with one shared split of the samples.
- **`pcv3whsv`** — HO-SVD (Tucker2) based: truncated SVD of the mode-2 and mode-3 unfoldings, globally and for every segment's training set. Local factors are matched to the global ones by permutation (`align = "optimal"`, Hungarian method; or `"greedy"`) and sign. Each held-out slab gets explained part `U2 * (U2k' Xi U3k) * U3'` plus an orthogonal part outside range(U2) x range(U3) with the norm of the local residual (`orth = "random"`: random mix of the segment's slabs; `"canonical"`: the slab's own residual; fixed fallback direction when needed). Projected on the global model, the PV-set reproduces cross-validation scores and orthogonal distances exactly, also for the smaller numbers of components listed as valid sub-ranks (r is valid if components 1..r are matched within 1..r in every segment; a warning is given otherwise). Score distances agree only when CV uses the global model's score metric.
- All three take a `seed` that makes random splits and random parts reproducible and restores the caller's random state.

Return values: R returns the array with attributes (HSV: `ncomp`, `cvind`, `orth`, `align`, `scale`, `prep`, `alignment`, `valid.subranks`). Python and MATLAB `pcv3whsv` return `(Xpv, info)` / `[Xpv, info]`; Python and MATLAB `pcv3wfu`/`pcv3wbu` return only the array. MATLAB uses positional arguments with `[]` for defaults, like `pcvpca`.

Rules that must stay the same in all three languages:
- **Preprocessing (HSV):** centering subtracts the mean slab; values constant over the samples are then set to exactly 0. Scaling within modes (`"none"`, `"mode2"`, `"mode3"`, `"both"`; for `"both"` mode 2 first, then mode 3 on the mode-2-scaled data). A variable has zero variance only if all its values are equal, and scaling it gives an error. No tolerance.
- **Numerical rank:** singular values above `sqrt(eps) * s1`; the number of components is reduced (with a warning) to what the global and all local models can supply.
- **Component limit in two-way `pcvpca`/`pcvreg`:** `nrows - (largest segment) - 1` (uneven manual splits are handled); error if it is below 1 (a local calibration set with fewer than 2 rows). MATLAB `pcvpca` also caps at 30 (known difference, see `docs/backlog/`).

Deliberately left out of 1.3.0: local CV scope, blockwise orthogonal part and PRESS for three-way data; Tucker2 fit/predict functions.

Files: R `R/R/pcv3w.R` (+ `R/demo3w.R`, excluded from the build), Python `Python/src/prcv/pcv3w.py`, MATLAB `MATLAB/pcv3wfu.m`, `pcv3wbu.m`, `pcv3whsv.m`, `pcv3wtools.m` (internal helpers returned as a struct of function handles). Tests: `R/tests/testthat/test-pcv3w.R`, `Python/tests/test_pcv3w.py`, `MATLAB/pcv3wTest.m`. R is the reference implementation; Python and MATLAB tests compare with the R reference files in `.tests/pcv3whsv/`.

### Key Implementation Files

| Language | Core algorithm | CV splitting | Helpers |
|----------|---------------|-------------|---------|
| R | `R/R/pcvpca.R`, `pcvpcr.R`, `pcvpls.R` | `R/R/pcvcrossval.R` | `R/R/pcvreg.R`, `R/R/getxpvorth.R` |
| Python | `Python/src/prcv/methods.py` | `Python/src/prcv/misc.py` | (in methods.py) |
| JS | `Javascript/src/index.js` | (in index.js) | (in index.js) |
| MATLAB | `MATLAB/pcvpca.m`, `pcvpcr.m`, `pcvpls.m` | `MATLAB/crossval.m` | `MATLAB/pcvreg.m`, `MATLAB/simpls.m` |
| R (3-way) | `R/R/pcv3w.R` | `splitcv3w` in pcv3w.R | (in pcv3w.R) |
| Python (3-way) | `Python/src/prcv/pcv3w.py` | `_splitcv3w` in pcv3w.py | (in pcv3w.py) |
| MATLAB (3-way) | `MATLAB/pcv3wfu.m`, `pcv3wbu.m`, `pcv3whsv.m` | `splitcv` in `pcv3wtools.m` | `MATLAB/pcv3wtools.m` |

### R-Specific Notes

- Uses roxygen2 for documentation generation (`man/` is auto-generated from source comments)
- R functions return D matrix as an attribute (`attr(result, "D")`) rather than as a tuple
- R NAMESPACE is auto-generated — do not edit manually

### Python-Specific Notes

- Package source is in `Python/src/prcv/`
- All core algorithms are in `methods.py` (~586 lines); CV split logic in `misc.py`
- Uses `scipy.linalg.svd` for decompositions; implements SIMPLS for PLS internally
- Numerical stability: epsilon = `1e-12`, constant column detection via `np.allclose`


## Working conventions (agreed with the maintainer)

- Write to the user in plain language; avoid jargon and acronyms. Keep code comments to one short line.
- Commit only when asked. The user does all pushes, merges, tags and uploads (CRAN, PyPI, File Exchange).
- Run one heavy computation at a time (no parallel R checks or test suites; the laptop overheats).
- Juices data is private: never commit it, never put it into `.tests/`, packages, examples or anything public. Outputs computed from it count as Juices data too. `.gitignore` blocks `*juice*.csv`.
- Code review procedure for new code: 3 independent Opus reviewers (effort high), judge their findings, fix, repeat until they converge; then Codex once as a second opinion (`codex exec --sandbox read-only ... - < prompt.md`; give the prompt on stdin, otherwise it waits for input).
- Deferred work goes to `docs/backlog/` (one file per item).

## Status (24 November 2026)

Released before this work: R 1.2.0 (`r-1.2.0`), Python 1.2.2 (`python-1.2.2`), MATLAB 1.2.0 (`matlab-1.2.0`).

Done on branch `three-way` (not merged to `master` yet):
- Three-way methods in R, Python and MATLAB, with tests and R reference files; two review rounds per language plus Codex.
- Two-way fixes in all three languages: component limit from the largest segment; clear error for local sets with fewer than 2 rows; R `pcvpca`/`pcvreg` use the first repetition (with a warning) if `cv` asks for several.
- All tests pass: R, Python, MATLAB Online, and the private Juices runs (R and Python).
- Release 1.3.0 prepared: versions (R DESCRIPTION date 2026-11-24, Python `pyproject.toml`, MATLAB `buildtoolbox.m` and `pcv.prj`), release notes in all READMEs (they say "November, 2026"; change if a release slips), Python 1.3.0 sdist and wheel in `Python/dist/` (twine check passed), R tarball `.releases/pcv_1.3.0.tar.gz` (`.releases/` is not tracked; `R CMD check --as-cran` found no package problems).

Left to do (user, in this order):
1. Push `three-way`, then merge into `master` when ready.
2. R: optionally run a remote check (`devtools::check_win_devel()`), tag `r-1.3.0`, submit `.releases/pcv_1.3.0.tar.gz` to CRAN (rebuild it if anything in `R/` changed).
3. Python: tag `python-1.3.0`, `twine upload Python/dist/prcv-1.3.0*`.
4. MATLAB: in MATLAB Online run `buildtoolbox`, commit the new `.mltbx`, tag `matlab-1.3.0`, upload to File Exchange. Optional: add the three-way methods to `MATLAB/doc/GettingStarted.mlx`.

Open items for later:
- `docs/backlog/matlab-pcvpca-caps-components-at-30.md` (MATLAB `pcvpca` caps components at 30, R and Python do not).
- HSV PV-set gives larger score distances (h) on the HO-SVD model than an independent test set when the model has many more components than the data's real complexity; orthogonal distances are fine. Tracked in the paper repo's backlog; may need a sentence in the help or a method change.
