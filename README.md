# sgev

R functions and simulation studies for second-generation e-values in sequential
Gaussian regression.

## Reproduce the paper

Use R 4.1 or later. The simulations use packages supplied with R and run
directly from the source tree. From the repository root, run

```sh
Rscript --vanilla simulations/reproduce.R
```

This runs the original and supplementary studies with fixed seeds, creates
the figures and table rows, and checks the results. The reference run used
R 4.4.1. The scripts record the R session in the output directories.

| Output directory | Contents |
| --- | --- |
| `output/full/figures/` | Figures 1–3 and S1–S3 |
| `output/full/results/` | Study summaries, paired comparisons and replicate data |
| `output/additional/results/` | Monitoring schedules, variance calibration, mixture scales, varying effects, worked examples and Tables S4–S7 |
| `output/additional/focus_results/` | Fixed-horizon grouping and reference-tolerance calculations |
| `output/verification/` | Rows for Tables S1–S7, table counts and numerical checks against the text |

For a shorter run, choose one of the following commands.

| Command | Purpose |
| --- | --- |
| `Rscript --vanilla simulations/run.R smoke` | Test the original studies on a smaller sample in `output/smoke/`. |
| `Rscript --vanilla simulations/run.R full` | Run the original studies and generate the six figures. |
| `Rscript --vanilla simulations/reproduce.R additional` | Run the supplementary studies and their checks. |
| `Rscript --vanilla simulations/reproduce.R check` | Repeat the checks using results from a full reproduction run. |

The smoke run uses fewer replications. Use the full run for comparisons
with the paper.

## Use the R package

From the repository root, install the package and run the sequential example.

```sh
R CMD INSTALL .
Rscript --vanilla inst/examples/sequential.R
```

In R, see `help("sgev", package = "sgev")` and
`help("sgev_scalar", package = "sgev")` for the interfaces and examples.
