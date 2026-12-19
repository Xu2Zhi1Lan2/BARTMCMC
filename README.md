# BART MCMC reproducibility materials

This repository contains the Gaussian and probit Bayesian additive regression tree (BART) experiments, the sampler that records posterior tree deviance (PTD), and the numerical illustrations in the supplement. All data are simulated.

## Reproduce the figures and tables

Run commands from the root of the repository. The analysis was tested with R 4.4.3 on Windows, ggplot2 3.5.1 and gridExtra 2.3. PDF output uses R's Cairo graphics device. If needed, install the plotting packages in R.

```r
install.packages(c("ggplot2", "gridExtra"), repos = "https://cloud.r-project.org")
```

Then run the following command in a terminal. This path requires no compilation or model fitting.

```sh
Rscript --vanilla reproduce.R
```

The script creates `outputs/paper/` and records the R session in `sessionInfo.txt`.

| Paper item | Output in `outputs/paper/` | Source |
| --- | --- | --- |
| Figure 1 | `figure1_ptd_diagnostics.png` and `.pdf` | [PTD analysis](analysis/ptd.R) |
| Figure 2 | `figure2_functional_contrasts_wilson.png` and `.pdf` | [Projection analysis](analysis/projections.R) |
| Table S1 | `table_S1.csv` | [PTD analysis](analysis/ptd.R) |
| Table S2 | `table_S2.csv` | [Projection analysis](analysis/projections.R) |

The CSV files retain unrounded values and report proportions on the 0 to 1 scale. For example, in the probit row of Table S2, 37 of 100 data sets have at least one random direction with R-hat above 1.05. Across all directions, 43 of 1,000 exceed the threshold.

[The archived inputs](data/paper_inputs.rds) contain 22,400 component-level diagnostic records from the 100 completed replicates and two matrices of PTD draws for Figure 1 (replicate 1, n = 1,000, Gaussian noise standard deviation 0.30 and the paired probit fit). Each matrix has 3,000 iterations and four chains. [The collection script](analysis/collect.R) extracts these inputs from the replicate files and removes repeated copies of the shared probit results.

## Run the simulations from source

The archived inputs above were generated with the PTD implementation at [commit f47c6a4](https://github.com/Xu2Zhi1Lan2/BARTMCMC/tree/f47c6a40302ecc060c6cdae5706896564fee5bc3). That revision includes its original installer and simulation scripts. Use it in a separate checkout to rerun the archived design with the original sampler.

Fresh fits on the current branch use the [four-move sampler with a corrected change acceptance probability](sampler/modified/src/dbarts/changeRule.cpp). The change proposal selects a variable with probability w and then samples uniformly from G rules compatible with the ancestors and descendants. The log acceptance ratio adds log(w_old/G_old) minus log(w_new/G_new) to the log posterior ratio. This changes the simulated paths even with the same seeds. New runs use `simulation/results/mh-v1/` to keep their checkpoints separate from earlier fits.

### Build the PTD sampler

Use an R package build toolchain with C, C++ and Fortran support (Rtools44 for R 4.4 on Windows). Run the installer once before starting any simulation workers.

```sh
Rscript --vanilla sampler/install.R
```

The installer extracts the bundled [CRAN dbarts 0.9-33 source](https://cran.r-project.org/src/contrib/Archive/dbarts/dbarts_0.9-33.tar.gz), applies the 12 replacement files in [sampler/modified](sampler/modified), installs the package into `simulation/Rlib/`, and checks that Gaussian and probit fits return finite PTD draws. The archive's SHA-256 is `d228b5015a537aeb99835af9e228c0963f37ae60e4e721c39308da2e4dcc085a`. The Git commit identifies the exact modifications to that release.

The [PTD calculation](sampler/modified/src/dbarts/likelihood.cpp) uses the log tree prior for both models. For Gaussian outcomes it also includes the log likelihood with the leaf parameters integrated out conditional on the residual variance. The sampler returns the resulting deviance in `fit$ptd`. The upstream dbarts source and its modifications are distributed under GPL version 2 or later. See [COPYING](sampler/COPYING) and the original package DESCRIPTION in the archive for attribution and license details.

### Check the change move

~~~sh
Rscript --vanilla sampler/check_change.R
~~~

The [regression test](sampler/check_change.R) compares transitions of the installed sampler with exact probabilities in a three-observation example. It covers equal and unequal variable weights, a split with two terminal children and a root with a nonterminal child.

### Check the installation on a small simulation

In a POSIX shell, run

```sh
SIM_MODE=local Rscript --vanilla simulation/run_replicate.R 1
```

In PowerShell, run

```powershell
$env:SIM_MODE = "local"
Rscript --vanilla simulation/run_replicate.R 1
$env:SIM_MODE = "full"
```

The small run uses two sample sizes and writes to `simulation/results/mh-v1/local/`. Its output is separate from the full study.

### Run the full study

The default mode is `full`. Each invocation runs one replicate. The following POSIX shell loop runs all 100 in sequence.

```sh
export SIM_MODE=full
for r in $(seq 1 100); do
  Rscript --vanilla simulation/run_replicate.R "$r" || exit 1
done
Rscript --vanilla reproduce.R --from-fits
```

For parallel execution, submit one job per replicate ID from 1 to 100. Each process checkpoints after each setting and skips completed replicate files. Run the final command after all 100 files are present in `simulation/results/mh-v1/full/`. It checks the files and writes to `outputs/from-fits/`, leaving the archived inputs and their analysis intact. Numerical results from fresh fits can vary across compilers and platforms.

### Design and seed allocation

[The full design](simulation/config.R) uses 50 trees, four chains per fit, one thread, 3,000 iterations per chain and 1,000 discarded iterations. For each replicate and sample size, the three Gaussian noise levels and one probit setting share the predictors, true signal and projection directions. The probit fit is reused across the three Gaussian comparisons. There are 1,200 Gaussian fits and 400 probit fits.

Let `r` be the replicate ID, `i` the one-based index in `(100, 250, 500, 1000)` and `j` the one-based index in `(0.15, 0.30, 0.60)`. Write `b = 27072026 + 100000*r`, `d = b + 1000*i` and `k = 3*(i-1) + j`.

| Random quantity | Seed |
| --- | --- |
| Predictors | `d` |
| Probit outcomes | `d + 1` |
| Gaussian outcomes | `d + 100 + j` |
| Random projection candidates | `d + 500` |
| Gaussian fit | `b + 100*k + 1` |
| Probit fit | `d + 2` |

[Data generation](simulation/DGP.R) uses `set.seed` for each draw group. [The replicate script](simulation/run_replicate.R) passes one seed per fit to `dbarts::bart`, which generates the four chains in a single call. The projection matrix is the thin QR basis formed from the centered signal, the constant vector and ten Gaussian vectors.

### Diagnostics and intervals

[The diagnostics](simulation/diagnostics.R) use classical unsplit R-hat and a short-lag IAT approximation. For 2,000 retained draws, the latter equals one plus twice the sum of all positive adjacent autocorrelation pairs, from lags (1, 2) through (31, 32). The analysis takes the maximum IAT over chains. It maximizes R-hat and IAT separately over the ten random directions within each data set. The sustained R-hat crossing times use the full chains.

[Figure 2 and Table S2](analysis/projections.R) use 95% Wilson intervals for data-set exceedance proportions. Median IAT intervals use 5,000 bootstrap resamples of data sets. The pooled random-direction intervals also use 5,000 resamples, keeping all ten directions from each sampled data set together. The seeds are `51000 + h` for medians and `71000 + h` for pooled proportions, where `h` indexes the corresponding ordered groups in the script.

## Supplementary illustrations

The four numerical scripts use base R and generate Figures S3 through S6, respectively, with the corresponding CSV summaries. Each writes to a separate `illustrations/assumption*_numerical_output/` directory. The default runs use the settings in the supplement and base seeds 20260824 through 20260827 in order.

```sh
Rscript --vanilla illustrations/assumption2_numerical_illustration.R
Rscript --vanilla illustrations/assumption3_numerical_illustration.R
Rscript --vanilla illustrations/assumption4_numerical_illustration.R
Rscript --vanilla illustrations/assumption5_numerical_illustration.R
```

[Figure S2](illustrations/schematics/toy_example_assumptions_2_4.tex) illustrates the uniform moment bound after m + 1 iterations (Lemma 1), the polynomial growth conditions (Assumption 2) and regional mixing separation (Proposition 1). Figure S2 compiles independently of Figure S1.

To build Figures S1 and S2, use a LaTeX distribution with standalone, TikZ, newtx, amsmath and graphicx. Compile the two panels before assembling Figure S1.

```sh
cd illustrations/schematics
pdflatex toy_example_panel_a.tex
pdflatex toy_example_panel_b.tex
pdflatex toy_example_figure_1.tex
pdflatex toy_example_assumptions_2_4.tex
```
