# BioRank | Code and synthetic data

**A Consensus-Driven Rank Fusion Framework for Biological Aging from Multiple Epigenetic Clocks**

This archive contains the R code for the model-based simulations and
semi-synthetic experiments in the main paper and Supplement Sections S2
and S3.2. It also includes a synthetic reference dataset and code to draw
the six experimental figures.

**Data availability.** The original ELEMENT data cannot be shared publicly.
All 525 profiles in `synthetic.csv` are artificial. Both experiments fit
parts of their data-generating models to the reference profiles. The public
example therefore demonstrates the full workflow and produces results
specific to the supplied synthetic data. Its numerical results will differ
from those reported in the paper.

## Quick start

Extract the ZIP into a single folder. In R or RStudio, set that folder as
the working directory. Keep the three R scripts and `synthetic.csv` together.

Install any missing packages once.

```r
install.packages(c("mgcv", "quantreg", "transport", "ggplot2", "patchwork", "scales"))
```

Run a short check of both experiments and all plots.

```r
source("simulation.R")
run_biorank(reps = 2, workers = 2)
```

A successful run creates **10 CSV files and 6 PDF figures** under `results/`.
Use the short run to check the installation and file paths. For the
1,000 replications per setting used in the study, run the following instead.

```r
source("simulation.R")
run_biorank(reps = 1000, workers = 4)
```

`reps` accepts integers from 1 to 1,000. Set `workers = 1` to run sequentially.
The scripts set their random seeds internally. Repeated runs overwrite
the corresponding outputs, so copy any results you want to keep first.

## Run individual components

| Script | Purpose |
| --- | --- |
| `simulation.R` | Shared statistical methods, model-based simulations, weighting comparisons, and the full workflow |
| `semi_synthetic.R` | Semi-synthetic generation, rank recovery, tail F-scores, and integrated alpha-precision |
| `plots.R` | Four local concordance figures and two F-score figures from saved CSV summaries |

From the R console, run only the blocks you need.

```r
# Model-based simulations
source("simulation.R")
run_simulation(reps = 1000, workers = 4)

# Semi-synthetic experiments
source("semi_synthetic.R")
run_semi_synthetic(reps = 1000, workers = 4)

# Redraw figures from existing results
source("plots.R")
run_plots()                  # All six figures
# run_plots("simulation")    # Four local concordance figures only
# run_plots("semi_synthetic") # Two F-score figures only
```

The equivalent terminal commands are

```sh
Rscript simulation.R 1000 4
Rscript semi_synthetic.R 1000 4
Rscript plots.R
```

`semi_synthetic.R` loads the shared functions from `simulation.R` without
running the model-based simulations. The two experiments can run in either
order. Plotting reads saved summaries and does not rerun the experiments.

## Reference data and experimental design

`AC_SexH` indicates sex (2 for female and 1 for male), `C_age` is chronological
age in years, and the remaining 11 columns are clock outputs. DNAmTL and
FuentealbaM2025 are already oriented so that higher values indicate more
advanced aging-related status. The file contains no participant identifiers.
To regenerate the example in a separate file, run

```r
source("simulation.R")
make_synthetic("synthetic_copy.csv")
```

**Model-based simulations.** Each replicate contains 500 subjects and five
clocks. The four models cover Gaussian errors, non-Gaussian errors,
age-dependent variance, and multiplicative errors with upward shocks.
Both sex strata use signal strengths of 0.5 and 1 for rho squared.
The weighting comparison uses Model 1 at rho squared 1 and evaluates
Equal, MADM, Vote, Dev-Y, and Dev-X on the same cohorts within each sex.

**Semi-synthetic experiments.** The generator uses age-specific medians,
a shared latent signal, and local residual variation. The noise models are
Gaussian and multivariate Student's t with 1, 3, 5, or 10 degrees of freedom.
Each clock is mapped back to its sex-specific reference distribution.
The methods are fitted to the pooled profiles. Only the newly generated
profiles have known target ranks and enter the rank-recovery metrics.

| Stratum | Reference profiles | Newly generated profiles | Pooled total |
| --- | ---: | ---: | ---: |
| Female | 278 | 222 | 500 |
| Male | 247 | 253 | 500 |

Both experiments use the same RMEM benchmark. It fits a separate fixed
age curve for each clock, a shared subject random intercept, and a common
error variance. The score is the empirical best linear unbiased prediction
of the random intercept.

## Output guide

### Model-based simulations — `results/simulation/`

| File | Contents |
| --- | --- |
| `global.csv` | Accuracy, Spearman correlation, fast and slow F-scores, and the individual clock selected by mean accuracy |
| `local-c-by-age.csv` | Local concordance for one-year age intervals starting at ages 10 through 17 |
| `clipping.csv` | Mean and standard deviation of lower and upper clipping counts in Models 1–3 |
| `weights-global.csv` | Overall performance under the five weighting schemes |
| `weights-local.csv` | Age-specific concordance under the five weighting schemes |

Performance means and Monte Carlo standard errors (MCSEs) use the original
metric scales. Multiply both by 100 for the table display. Clipping counts
are numbers of readings per replicate.

### Semi-synthetic experiments — `results/semi_synthetic/`

| File | Contents |
| --- | --- |
| `rank-results-100.csv` | Accuracy, Spearman correlation, local concordance, and mean absolute rank error (MAE), with MCSEs |
| `f-score.csv` | Fast and slow F-scores by sex, method, noise model, and tail fraction from 0.01 to 0.25 |
| `fidelity-summary.csv` | Integrated alpha-precision and the mean absolute coverage gap in percentage points |
| `generator-diagnostics.csv` | Sample sizes, fitted and rescaled signal strength, and median Gaussian interval coverage |
| `gaussian-coverage.csv` | Leave-one-out coverage of nominal 95% Gaussian residual intervals for each clock |

In `rank-results-100.csv`, accuracy, Spearman correlation, and local
concordance are multiplied by 100. Rank MAE is in percentile points.
Lower MAE and higher values of the other three metrics indicate better
rank recovery. Local concordance weights age intervals by the number of
comparable pairs. Predicted ties receive half credit.

F-scores and integrated alpha-precision use a 0–1 scale. An F-score is
undefined when both the true and predicted tail groups are empty.
`n_defined` records how many replications contribute to a mean. MCSEs
are unavailable when fewer than two replications contribute.

### Figures — `results/plots/`

The four local concordance PDFs use `local-c-by-age.csv`. The two F-score
PDFs use `f-score.csv` and show Hannum as the individual clock displayed
in the paper. The highest-accuracy clock can differ in the public example.

## Tested environment

R 4.4.2 on Windows with mgcv 1.9-4, quantreg 6.1, transport 0.15-4,
ggplot2 4.0.0, patchwork 1.3.2, and scales 1.4.0.
