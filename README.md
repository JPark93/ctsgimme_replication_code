# Continuous-Time Subgrouping of Heterogeneous Time-Series

We generated 500 samples of 60 individuals at each of three subgroup effect sizes.
For each sample, we retained 200 observations per individual at intervals of
0.50, 1.00, and 5.00 and fitted both cts-gimme and S-GIMME to the same series.

## Figures 2–5

Run the commands from the repository root. The figures require R with Cairo
support and the packages `ggplot2`, `dplyr`, and `scales`.

```sh
Rscript 03_figures.R
```

This reads the saved summaries in `data/paper/` and writes four PDFs to
`figures/`. To recompute the adjusted Rand indices (ARIs) and the pairwise
classifications from the subgroup assignments, install `mclust` and run

```sh
Rscript 03_figures.R --memberships=data/paper/memberships.csv.gz --out-dir=figures/recomputed
```

The file names correspond to those used in the LaTeX source. In order,
Figures 2–5 show mean ARI, the proportion of replications with ARI > .70,
the paired difference in ARI, and the consistency of pairwise classifications.

## Data generation and model fitting

Install the additional packages in R.

```r
install.packages(c("OpenMx", "expm", "ctgimme", "mclust", "remotes"))
remotes::install_version("gimme", version = "0.7-18", upgrade = "never")
```

To run one replication under weak effects at all three intervals, use

```sh
Rscript 01_generate_data.R --effects=Weak --replications=1 --retain-only=true
Rscript 02_fit_models.R --effects=Weak --replications=1 --cores=4
```

For the full study, run

```sh
Rscript 01_generate_data.R --workers=4 --retain-only=true
Rscript 02_fit_models.R --cores=4
Rscript 03_figures.R --memberships=results/memberships.csv --out-dir=figures/refitted
```

`01_generate_data.R` uses the drift matrices in `data/truth/`. The option
`--retain-only=true` saves the 460 distinct observations per individual used
across the three intervals (approximately 2.5 GB). Saving all 100,000
observations requires approximately 540 GB. Each worker uses about 1 GB of RAM.

`02_fit_models.R` saves the subgroup assignments in `results/memberships.csv`
and the recovery measures in `metrics.rds` for each replication and interval.
`R/metrics.R` also allows S-GIMME to report a subgroup with no subgroup-level
paths. This change applies only to the current R session.

The original analyses used `ctsgimme`. The fitting script uses `ctgimme` and
`gimme` 0.7-18. Software versions and random starts may affect the estimates.
Use the saved assignments to reproduce the reported subgroup comparisons.

## Table 4

`Table_4_counts.csv` gives the number of samples in which each method identified
one to 60 groups (`k_1` through `k_60`) in the additional one-population
conditions. The column `k_gt_1_percent` gives the percentage in which more than
one group was identified. The scripts above simulate the three-subgroup design.
