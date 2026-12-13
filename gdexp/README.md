# gdexp 0.1.0 — development draft

Computational Efficiency of Full-Batch and Mini-Batch Gradient Descent for
Exponential Regression: A Pharmacokinetic Application.

One public function, `gd_exp()`, fits `C0 * exp(-k * t)` by fixed-step gradient
descent. Full-batch uses all data; mini-batch shuffles paired indices and uses
all observations including the remainder. The full training MSE after each
completed epoch is compared against `mse_nls + tolerance`. Invalid proposed
parameters are rejected as a pair, retaining the last accepted parameters.
`converged` means target attained, not global optimality.

## Install and run (RStudio Console)

From the extracted source folder's parent directory:

```r
install.packages("gdexp", repos = NULL, type = "source")
library(gdexp)
source(system.file("examples", "quick_demo.R", package = "gdexp"))
```

Or install the provided `gdexp_0.1.0.tar.gz` with `install.packages(file.choose(), repos=NULL,type="source")`.
This is a manually assembled source archive, not an R CMD build product.
The core uses base R; the example/benchmark uses the standard stats package.

## Automated tests

```r
install.packages("numDeriv")
source(system.file("examples", "test_run.R", package = "gdexp"))
```

Seven test groups: numerical-gradient comparison, known answer, NLS reference,
edge cases/remainder, invalid inputs, parameter validation, reproducibility.
The test prints PASS only after the corresponding assertions succeed. An
error means a test failed and must be investigated. `numDeriv` is test-only.

## Experiments

```r
# Quick pilot: 2 sample sizes, 2 repetitions, 14 GD runs if all NLS fits succeed.
Sys.setenv(GD_FULL = "0")
source(system.file("experiments", "run_benchmark.R", package = "gdexp"))
# Full benchmark: 4 sample sizes, 5 repetitions, 75 GD runs if all references succeed.
Sys.setenv(GD_FULL = "1")
source(system.file("experiments", "run_benchmark.R", package = "gdexp"))
```

Each repetition uses the same data and reference for all methods, and separate
seeds for data and shuffling. Runtime is optimization elapsed time, excluding
NLS, input validation, generation and plots. Successful-run means and SDs,
all-run target attainment and paired speedup are saved. A failed NLS reference
is separately recorded and its block skipped; convergence percentages use
attempted GD runs. Zero-resolution runtime means speedup is undefined.
The simulator (C0=10, k=.3, sigma=.2, uniform times 0–12), learning rate .001,
tolerance .001, initial values 8 and .2, max epochs 50000, and 5 repetitions
are provisional; confirm against the team's actual simulator and pilot results.
The pilot is not sufficient for final research conclusions. Output folders
are not overwritten; set `GD_OUT` to a new folder to repeat the experiment.

## Build / check (Terminal in parent directory)

Install `numDeriv`, `knitr`, and `rmarkdown`; install Pandoc if necessary.

```sh
R CMD build gdexp
R CMD check gdexp_0.1.0.tar.gz
```

Review `gdexp.Rcheck/00check.log`. This release has not been installed, built
or checked by R in the authoring environment because R is unavailable there.
The included Rd file and NAMESPACE are manually written; the roxygen comments
are explanatory and do not need regeneration for this draft. Confirm actual
authors and email in DESCRIPTION and the license before submission. Review
course policy on assisted code and cite/disclose assistance as required.

## Attribution and limitations

The exponential model and analytical gradient formulas follow the team's
project proposal. Background sources listed in the proposal include the R
manual, *Statistical Machine Learning with R* optimization notes and NRC
*Pharmacokinetics in Risk Assessment*. Verify bibliographic details and actual
sources used before submission. R `stats::nls()` supplies the reference;
`numDeriv::grad()` is used only for verification. `knitr` and `rmarkdown`
build the vignette. The proposal also mentioned `bench`; this draft instead
uses `proc.time()` and does not measure memory allocation. No external GD
optimizer is called. Fixed-step GD can be slow or unstable; NLS is not a
certified global optimum. User must supply an appropriate same-data reference.
Authorship, version and MIT license are provisional pending team confirmation.
