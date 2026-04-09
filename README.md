# CORE-QTL

<!-- badges: start -->
  [![R-CMD-check](https://github.com/ytliu36/CORE-QTL/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/ytliu36/CORE-QTL/actions/workflows/R-CMD-check.yaml)
  <!-- badges: end -->
  
**CORE-QTL** (Co-expression QTL) is an R package for mapping co-expression quantitative trait loci (co-eQTLs) from single-cell RNA sequencing (scRNA-seq) data. Given a pair of genes and a genetic variant (SNP), it tests whether the genotype affects the co-expression level between the two genes across cells, while accounting for the measurement error, technical noise and within-subject dependence of scRNA-seq.

The method is based on a Generalized Estimating Equations (GEE) framework estimated via Iteratively Reweighted Least Squares (IRLS), building on mean and variance estimates from [CS-CORE](https://github.com/ChangSuBiostats/CS-CORE).

---

## Installation

CORE.QTL depends on [CS-CORE](https://github.com/ChangSuBiostats/CS-CORE), which must be installed first:

```r
# Install CS-CORE (not on CRAN)
devtools::install_github("ChangSuBiostats/CS-CORE")

# Install CORE.QTL
devtools::install_github("ytliu36/CORE-QTL")
```

---

## Input Data Requirements

| Argument | Type | Dimensions | Description |
|----------|------|-----------|-------------|
| `X` | matrix | n_cell × 2 | Raw scRNA-seq count matrix for the two genes being tested. Row names must be cell IDs. |
| `Geno` | matrix | n_ind × 1 | Genotype dosage (0/1/2) for all individuals. Row names must be individual IDs. |
| `Bar` | data frame | n_cell × 2 | Barcode table linking cells to individuals. Must have columns `ind_ID` and `cell_ID`. |
| `seq_depth` | matrix | n_cell × 1 | Sequencing depth (total counts) per cell. |
| `Covar` | data frame | n_ind × p | *(Optional)* Individual-level covariates (e.g., age, sex, ancestry PCs). |
| `Cell_covar` | data frame | n_cell × p | *(Optional)* Cell-level covariates (e.g., batch, cell quality metrics). |

**Key constraint:** `X`, `Bar`, and `seq_depth` must all be ordered consistently — rows of `Bar` define which individual each cell belongs to, and `rownames(X)` must match `Bar$cell_ID`.

---

## Quick Start

```r
library(CORE.QTL)

set.seed(42)

# --- Simulate toy data ---
n_ind          <- 30   # number of individuals (CSCORE needs sufficient sample size)
n_cell_per_ind <- 50   # cells per individual
n_cell         <- n_ind * n_cell_per_ind

# Cell-individual barcode table
Bar <- data.frame(
  ind_ID  = rep(paste0("ind", 1:n_ind), each = n_cell_per_ind),
  cell_ID = paste0("cell", 1:n_cell)
)

# Sequencing depth: represents total library size across ALL genes (not just the 2 tested)
# Typical scRNA-seq depths are in the thousands
seq_depth <- matrix(rpois(n_cell, lambda = 2000), ncol = 1,
                    dimnames = list(Bar$cell_ID, "depth"))

# Raw scRNA-seq count matrix for the 2 genes being tested
# Counts should be small relative to seq_depth (as in real scRNA-seq)
X <- matrix(
  rpois(n_cell * 2, lambda = 3),
  nrow = n_cell, ncol = 2,
  dimnames = list(Bar$cell_ID, c("GeneA", "GeneB"))
)

# Genotype dosage (0/1/2) for each individual
Geno <- matrix(
  sample(0:2, n_ind, replace = TRUE),
  ncol = 1,
  dimnames = list(paste0("ind", 1:n_ind), "SNP1")
)

# --- Run CORE-QTL (C++ version recommended) ---
result <- CORE_QTL_wls_cpp(
  X         = X,
  Geno      = Geno,
  Bar       = Bar,
  seq_depth = seq_depth
)

print(result)
```

Example output:

```
         Beta0        Beta1         Var0         Var1          Cov    z_stat conv
1 5.522031e-09 2.907699e-09 4.165264e-16 3.265952e-16 1.113825e-16 0.1608958 TRUE
```

---

## Output Interpretation

| Column | Description |
|--------|-------------|
| `Beta0` | Baseline co-expression estimate (intercept) |
| `Beta1` | Change in co-expression per unit increase in genotype dosage — the co-eQTL effect of interest |
| `Var0` | Variance of `Beta0` (sandwich estimator) |
| `Var1` | Variance of `Beta1` (sandwich estimator) |
| `Cov` | Covariance between `Beta0` and `Beta1` |
| `z_stat` | Test statistic for `Beta1 = 0`; convert to two-sided p-value with `2 * pnorm(-abs(z_stat))` |
| `conv` | `TRUE` if the IRLS algorithm converged within `max_iter` iterations |

---

## Choosing Between R and C++ Versions

- **`CORE_QTL_wls_cpp`** — recommended for all standard use; the inner GEE iterations are implemented in C++ (RcppArmadillo), giving substantially faster runtimes on large datasets.
- **`CORE_QTL_wls_R`** — pure R implementation; useful for debugging, understanding the algorithm step-by-step, or when Rcpp compilation is unavailable.

Both functions accept identical arguments and return identical output.

---

## Key Optional Parameters

| Parameter | Default | When to change |
|-----------|---------|---------------|
| `quantile_adj` | `FALSE` | Set to `TRUE` to stabilize working-covariance estimation when variance weights are highly skewed (e.g., very heterogeneous cell populations) |
| `scale` | `TRUE` | Set to `FALSE` to skip standardizing the design matrix; not recommended unless you have a specific reason |
| `converge_crt` | `1e-5` | Loosen (e.g., `1e-4`) for faster convergence on large problems; tighten for higher precision |
| `max_iter` | `15` | Increase if convergence warnings appear frequently |

---

## Citation

If you use CORE.QTL in your research, please cite:

> Liu Y, Zhang J, Su C. *CORE-QTL: A Statistical Framework for Single-cell Co-expression QTL Mapping.* (preprint/paper reference to be added)

