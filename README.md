# gdexp 0.1.0

**Computational Efficiency of Full-Batch and Mini-Batch Gradient Descent for Exponential Regression: A Pharmacokinetic Application**

STAT 8670 — Computational Methods in Statistics | Fall 2026  
Georgia State University  
Group 2: Jennifer Guo, Jieun Park, and Duc Pham

## Overview

`gdexp` is an R package for estimating the parameters of a two-parameter nonlinear exponential regression model using Full-Batch and Mini-Batch Gradient Descent. The package also allows users to compare computational efficiency, estimation accuracy, and convergence behavior under common experimental conditions.

The model is `Y = C0 * exp(-k * t) + error`, where `C0` is the initial drug concentration, `k` is the elimination rate constant, and `t` is the observation time.

The main function, `gd_exp()`, uses analytical gradients and a fixed, user-configurable learning rate. Full-Batch uses all observations for each update. Mini-Batch shuffles paired observation indices before each epoch and processes every observation, including any incomplete final batch. The full-data training MSE is checked before optimization and after each completed epoch against the common target `mse_nls + tolerance`. Invalid parameter updates are rejected as a pair, retaining the last valid parameter values. A successful convergence status means that the target was reached, not that a global optimum was established.

## Software environment

The following versions were recorded in the project's RStudio environment:

| Software | Version | Purpose |
|---|---|---|
| R | 4.5.2 | Programming environment |
| gdexp | 0.1.0 | Exponential regression and gradient descent |
| stats | 4.5.2 | Nonlinear Least Squares (NLS) reference |
| numDeriv | 2016.8.1.1 | Numerical gradient checking in tests |
| knitr | 1.51 | Vignette generation |
| rmarkdown | 2.30 | Vignette documentation |

The package requires R 4.0.0 or later. The core optimization methods use base R; `numDeriv`, `knitr`, and `rmarkdown` are suggested packages, not required for the core optimizer. The benchmark was conducted on 64-bit Windows 10 with an AMD Ryzen 7 2700X processor (3.70 GHz) and 32 GB RAM, without GPU acceleration.

## Installation

Repository: <https://github.com/3n00bE/stat8670_final_project>

For the exact repository snapshot used in the report, use the commit identifier recorded in the report's Software availability and reproducibility section.

Download `gdexp.rar` from that snapshot and extract it. In the RStudio Console, set the working directory to the parent directory of the extracted `gdexp` folder, then run:

```r
install.packages("gdexp", repos = NULL, type = "source")
library(gdexp)
packageVersion("gdexp")
```

If a standard source archive (`gdexp_0.1.0.tar.gz`) is available or has been built using the instructions below, it can be installed instead:

```r
install.packages("gdexp_0.1.0.tar.gz", repos = NULL, type = "source")
library(gdexp)
```

Run `?gd_exp` to view the function documentation.

## Package workflow and example

The main function has the following interface:

```r
gd_exp(t, y, mse_nls, C0_init, k_init,
       step_size = 0.001, batch_size = length(t),
       tolerance = 0.001, max_epochs = 50000L)
```

Prepare paired observation times and concentrations, fit a suitable NLS model on the same dataset to obtain its reference MSE, choose positive initial parameter values, and configure the optimization settings. Set `batch_size = length(t)` for Full-Batch or a smaller positive integer for Mini-Batch. Set a random seed before Mini-Batch fitting to reproduce batch shuffling.

The included worked example uses eight observations, fixed measurement errors, and seed 123 for Mini-Batch. Run it in the RStudio Console:

```r
library(gdexp)
source(system.file("examples", "quick_demo.R", package = "gdexp"))
```

The example fits both methods to the same dataset using a common NLS-based MSE target and reports parameter estimates, final MSE, epochs, iterations, computing time, convergence status, and stopping reason. The function also returns MSE history for completed epochs. This example demonstrates package functionality rather than computational superiority.

## Automated tests

Run the seven automated test groups using the installed package:

```r
install.packages("numDeriv")
library(gdexp)
source(system.file("examples", "test_run.R", package = "gdexp"))
```

The test groups cover:

1. Analytical versus numerical gradient comparison.
2. Known parameter solution.
3. NLS reference comparison.
4. Edge cases, including incomplete batches and an initially satisfied target.
5. Invalid inputs.
6. Parameter validation.
7. Reproducibility under the same random seed, excluding elapsed time.

A PASS message is printed only after the corresponding assertions succeed. An error indicates a test failure that should be investigated. The same test suite is included in `gdexp/tests/run-tests.R` for package checking.

## Reproducing the experiments

The benchmark generates all datasets internally; no external data are required. Execute the following commands in the RStudio Console after installing the package.

### Pilot experiment

```r
library(gdexp)
Sys.setenv(GD_FULL = "0", GD_OUT = "pilot_results")
source(system.file("experiments", "run_benchmark.R", package = "gdexp"))
```

The pilot uses sample sizes 100 and 1,000, two repetitions per setting, and 14 gradient descent runs when all NLS references are valid. It supports the selected learning rate of 0.001 but does not establish an optimal learning rate.

### Main experiment

```r
library(gdexp)
Sys.setenv(GD_FULL = "1", GD_OUT = "main_results")
source(system.file("experiments", "run_benchmark.R", package = "gdexp"))
```

Use a new output directory for each repeated experiment. The script refuses to overwrite a directory containing `raw_results.csv`.

### Experimental settings

| Setting | Value |
|---|---|
| True initial concentration | C0 = 10 |
| True elimination rate constant | k = 0.3 |
| Observation times | Uniform(0, 12) hours |
| Measurement errors | Independent Normal(0, 0.2^2), independent of times |
| Sample sizes (n) | 100, 1,000, 10,000, 50,000 |
| Full-Batch size | n |
| Candidate mini-batch sizes | 32, 64, 128 (only sizes smaller than n) |
| Initial parameters | C0 = 8, k = 0.2 |
| Fixed learning rate | 0.001 |
| MSE tolerance | 0.001 |
| Maximum epochs | 50,000 |
| Repetitions | 5 per setting |
| Valid experimental settings | 15 |
| Simulated datasets | 20 |
| Completed runs in the reported study | 75 |

Within each sample size and repetition, all methods use the same dataset, starting parameters, learning rate, and NLS-based MSE target. The four pilot datasets are reused in the main experiment. The execution order of the methods is randomized to reduce potential order effects.

### Random seeds

For sample size index `j` (starting at 1) and repetition number `r` (starting at 1), the benchmark uses:

| Purpose | Seed |
|---|---|
| Data generation | `10000 + 100*j + r` |
| Mini-Batch shuffling | `20000 + 100*j + r` |
| Method execution order | `30000 + 100*j + r` |

### Evaluation metrics

- Computational efficiency: mean elapsed optimization time in seconds, standard deviation, and the ratio of Full-Batch to Mini-Batch mean runtime over paired successful runs.
- Estimation accuracy: mean absolute errors of C0 and k, and mean final training MSE.
- Convergence: percentage of attempted GD runs reaching the target, mean completed epochs, and mean parameter updates.

Runtime includes gradient calculations, parameter updates, batch shuffling, and full-data MSE evaluation. It excludes data generation, NLS fitting, initial input checks, and plotting. Means and standard deviations are calculated over successful runs. Failed NLS references are logged separately and the corresponding dataset is skipped. Speedup is undefined if either paired mean runtime is zero or unavailable.

### Generated results

The benchmark saves its output to the directory specified by `GD_OUT`.

| File | Contents |
|---|---|
| `raw_results.csv` | Individual runs, seeds, estimates, runtime, and convergence status |
| `summary_results.csv` | Mean runtime, SD, accuracy, and convergence by setting |
| `speedup_results.csv` | Paired runtime speedup ratios |
| `example_history.csv` | Training MSE history for the first valid dataset |
| `runtime.png` | Benchmark runtime plot |
| `convergence.png` | Target success rate plot |
| `speedup.png` | Speedup plot, when available |
| `history.png` | MSE history plot, when available |
| `session_info.txt` | R session and software information |
| `nls_failures.csv` | NLS reference failures, if any |

To view the results used to construct the report tables:

```r
results <- read.csv("main_results/summary_results.csv")
speedups <- read.csv("main_results/speedup_results.csv")
print(results)
print(speedups)
```

The benchmark generates the original performance plots. The reformatted runtime figure in the report (`gdexp_runtime_final.png`) is a separate presentation figure; reproducing its exact appearance requires its separate plotting script and the original summary data.

## Main findings

In the reported main experiment, all 75 runs reached the common MSE target. MB32 had the lowest mean runtime at each tested sample size. At 50,000 observations, Full-Batch required an average of 55.430 seconds, compared with 0.522 seconds for MB32, corresponding to an approximately 106-fold speedup. The methods produced comparable parameter estimation accuracy under the tested conditions. Mini-Batch was not always faster for small datasets.

Numerical results can be reproduced using the same software environment, settings, and seeds. Elapsed computing time and speedup may vary with hardware and system conditions.

## Build and package verification

Run the following commands in the Terminal from the parent directory of the gdexp source folder:

```bash
R CMD build gdexp
R CMD check --no-manual gdexp_0.1.0.tar.gz
```

The package was successfully checked using R 4.5.2 on Windows 10.

| Check result | Status |
|---|---:|
| Errors | 0 |
| Warnings | 0 |
| Notes | 0 |

All seven automated test groups passed. The package examples and vignette checks also passed. PDF reference manual generation was excluded using the --no-manual option.

## Limitations and future work

The package uses a two-parameter exponential model, a fixed learning rate, and a user-supplied same-data NLS reference. The reported experiments use simulated data, a limited range of batch sizes, and five repetitions per setting. Reaching the MSE target does not guarantee a global optimum. Memory allocation and GPU performance were not evaluated.

Future work could use grid search to compare candidate learning rates for each method and batch size, investigate adaptive learning rates, include more repetitions, and evaluate more complex pharmacokinetic models and real-world data.

## Attribution and license

The core optimization algorithms are implemented in R without an external gradient descent optimizer. `stats::nls()` supplies the reference solution, `numDeriv::grad()` is used for gradient verification, and `knitr` and `rmarkdown` support the vignette. Scientific references and any required attribution or disclosure of assistance should be documented in the accompanying report in accordance with course policy.

The package DESCRIPTION declares `MIT + file LICENSE`. The current LICENSE file still contains a provisional copyright holder; the project team should confirm the copyright holder and license before public distribution.
