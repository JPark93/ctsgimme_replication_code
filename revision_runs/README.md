# Additional simulations for Tables 4 and 5

Run the scripts from the repository root. To obtain both tables and the
diagnostics reported in the text, use

```sh
Rscript revision_runs/summarize.R
```

This requires only base R. The 12,440 rows in [results.csv.gz](data/results.csv.gz)
are indexed by the number of generating groups, condition, replication, and method.
[memberships.csv.gz](data/memberships.csv.gz) gives the assignments for the 60
simulated individuals in columns `id_1` through `id_60`.

## Conditions

We retained 200 observations per individual at intervals of 0.50 unless
series length varied. Each sample used the weak-effect drift matrices in
`data/truth/Weak.rds`. For Table 4, we selected one of the three matrices
for all 60 individuals, cycling through the matrices across replications.
For Table 5, 20 individuals belonged to each subgroup.

| Condition | One group (Table 4) | Three subgroups (Table 5) |
|---|---|---|
| `reference` | Identical drift matrices | Identical drift matrices within each subgroup |
| `magnitude` | Each of three shared coefficients multiplied by an independent draw from U(.90, 1.10) | Normal deviations (SD = .15) added to the two subgroup-specific coefficients, retaining their signs and a stable drift matrix |
| `length` | Series lengths drawn from a truncated normal distribution (M = 200, SD = 50, limits 100 and 300) and rounded | Same as Table 4 |
| `both` | — | Both magnitude and length varied |
| `equal_me` | Common measurement-error variances set to one fourth of the stationary process variances | Same calculation using the average stationary variances across subgroups |
| `unequal_me` | Common variances multiplied by individual draws from U(.25, 1.75) divided by their sample mean | Same as Table 4 |

The two measurement-error conditions used the same latent series and
standardized errors. We fixed the measurement-error variances at their
common means when fitting the continuous-time models.

We compared cts-gimme with PAM (`pam`) and S-GIMME (`sgimme`) in every
condition. We also fitted cts-gimme with Walktrap (`walktrap`) in the first
four conditions of Table 5. Each condition includes 500 replications except
for unequal series lengths in Table 4, where the first 220 matched
replications were available for both procedures.

## Refitting the models

Data generation requires `expm` and scoring the three-subgroup conditions
requires `mclust`. For the continuous-time fits, we used
[OpenMx 2.22.10-15](https://github.com/OpenMx/OpenMx/blob/b592c22705c22e6b16e37cf348b70491e11c7ab4/README.md#development-versions).
To build this version, follow the linked instructions using commit
`b592c22705c22e6b16e37cf348b70491e11c7ab4` and `make cran-install`.
The remaining packages can be installed in R with

```r
install.packages(c("expm", "mclust", "igraph", "nloptr", "remotes"))
remotes::install_github("JPark93/ctgimme@41ed29a28c6f7d617314a8c9fa8992cf9cc7a0b1", upgrade = "never")
remotes::install_version("gimme", version = "0.7-18", upgrade = "never")
```

To fit the first sample in Table 4 with both methods, run

```sh
Rscript revision_runs/run.R --groups=1 --condition=reference --replications=1 --cores=4
Rscript revision_runs/summarize.R results/revision/results.csv
```

For the full set of comparisons, run

```sh
Rscript revision_runs/run.R --groups=all --condition=all --replications=1:500 --workers=4
Rscript revision_runs/summarize.R results/revision/results.csv
```

Use `--method=pam`, `--method=sgimme`, or `--method=walktrap` to select one
method. `--workers` sets the number of samples fitted in parallel and
`--cores` the number of cores per continuous-time fit. Both default to one.
The scripts stop after subgroup assignment. They save each completed fit
in `results/revision/fits/` and reuse it on subsequent runs. Each command
writes `results.csv` and `memberships.csv` for the selected comparisons.
Use a new `--out-dir` to start a separate run.

For Table 4, `score.R` tests the association between the estimated groups
and series length or measurement-error multiplier using 999 permutations.
Ties in the permutation statistic can yield small differences in p-values
across systems. For Table 5, we match labels one to one. Individuals in
unmatched groups count as misclassified.
