# Design-based nested instrumental variable analysis

R code for the simulations and the trial analysis in *Design-based nested instrumental variable analysis* (earlier version: arXiv:2511.21992). Base R only; no packages are needed.

## Contents

| File | What it does |
|---|---|
| `R/inference.R` | The methods: confidence sets for ACO-SATE and SW-SATE (Theorem 1), test of homogeneity (Theorem 2), test under the partly biased scheme (Theorem 3), compliance rates (Proposition 2) |
| `R/dgp.R` | Data-generating processes of Section 5 |
| `simulations/1_randomization.R` | Section 5.1: Tables 2 and S2-S8 |
| `simulations/2_partly_biased.R` | Section 5.2: Tables 3 and S9 |
| `simulations/3_homogeneity.R` | Sections 5.1 and S3.4: Table S10 |
| `application/plco_analysis.R` | Section 6: PLCO trial |
| `tests/` | Checks of the functions, and a run of the trial analysis on synthetic data |
| `results/` | Output of the simulation scripts, one CSV file per table |

## Reproducing the simulations

From the repository root:

```
Rscript run_all.R
```

This takes about 15 minutes on one core and writes every table to `results/`. Each script can also be run alone, with the number of replicates as an optional argument, for example `Rscript simulations/3_homogeneity.R 200`. Seeds are fixed for each setting.

| Script | Replicates | Settings |
|---|---|---|
| `1_randomization.R` | 1000 | I = 100, 500, 1000; p = 0.3, 0.5, 0.7; mu = 0, 0.25, 0.5, 1; normal, uniform and exponential effects; switchers and always-compliers; plus exactly two switchers per stratum |
| `2_partly_biased.R` | 5000 | I = 100, 500, 1000; Gamma = 1.1, 1.2, ..., 2; Submodels I and II, and Submodel II with fixed strata |
| `3_homogeneity.R` | 2000 | I = 100, 500, 1000; p = 0.2, 0.4; delta = 0, 0.25, 0.5, 1 |

## Definitions used in the tables

- **Coverage** is one minus the rejection rate at the true value, because the confidence set is the inverted test. Limits are computed in closed form, not on a grid.
- **Length** is computed within 5 units of the true value. Sets that are not a single interval in that window are left out, so length is understated where `unbounded` (percent of sets that are unbounded) is not zero.
- **SD** and **S** are 100 times the exact randomization standard deviation of T/4 and its estimate, averaged over replicates; T is the statistic defined in the paper.
- Exponential effects with mean `mu = 0` are identically zero.
- Tests in Tables 3 and S9 are one-sided at level 5%. All others are two-sided at level 5%.
- In `table3.csv` and `tableS9.csv`, `thm1` and `thm3` refer to the tests of Theorems 1 and 3; entries are percentages.

## Trial data

The matched PLCO data are not distributed. De-identified trial data can be requested from the National Cancer Institute's [Cancer Data Access System](https://cdas.cancer.gov/datasets/plco/22/). `application/plco_analysis.R` describes the file it expects. `Rscript tests/plco_synthetic.R` runs it on synthetic data with the uptake and seven-year case counts of Table 4. The primary outcome is colorectal cancer confirmed within 7 years of randomization; the script also reports horizons of 5 and 10 years and all follow-up.

The code that constructs the matched strata is not included.

## License

CC0 1.0 Universal; see `LICENSE`.
