#' Compute eta in working covariance of GEE using weighted least squares
#'
#' This function calculates eta for a given residual vector, individual cell matching and sequencing depth.
#' There is option to conduct quantile adjustment to stabilize estimation.
#'
#'@param e_i Numeric vector for residual
#'@param ind_cell List for matching individual (chr) and cells (chr)
#'@param seq_2 Numeric vector for seq_depth^2
#'@param seq_4 Numeric vector for seq_depth^4
#'@param var1 Numeric vector for estimated variance of gene1
#'@param var2 Numeric vector for estimated variance of gene2
#'@param quantile_adj Bool value for whether conduct quantile adjustment
#'@param q1 Numeric value, 25th quantile of varx for all individuals
#'@param q3 Numeric value, 75th quantile of varx for all individuals
#'@return Numeric value for eta estimation
#'@keywords internal
eta_sq_wls <- function(e_i, ind_cell, seq_2, seq_4, var1 ,var2, quantile_adj, q1 = NULL, q3 = NULL) {
  eta_num <- 0
  eta_den <- 0
  for (i in seq_along(ind_cell)) {
    e_ic <- e_i[ind_cell[[i]]]
    s_ic2 <- seq_2[ind_cell[[i]]]
    s_ic4 <- seq_4[ind_cell[[i]]]
    varx1 <- var1[ind_cell[[i]]] # weight based on gene1
    varx2 <- var2[ind_cell[[i]]] # weight based on gene2
    varx <- outer(varx1*varx2,varx1*varx2)
    if (quantile_adj){varx<-pmax(pmin(varx, q3), q1)} # option for adjusting for quantiles of weights
    num <- (e_ic * s_ic2) %*% t(e_ic * s_ic2) / varx # numerator for each individual
    den <- s_ic4 %*% t(s_ic4) / varx # denominator for each individual
    eta_num <- eta_num + sum(num) - sum(diag(num))
    eta_den <- eta_den + sum(den) - sum(diag(den))
  }
  return(eta_num / eta_den)
}

#' Compute tau in working covariance of GEE using weighted least squares
#'
#' This function calculates tau for a given residual vector and sequencing depth.
#' The quantile adjustment in tau is included in the main function CORE_QTL_wls_R() and CORE_QTL_wls_cpp()
#'
#'@param e_i Numeric vector for residual
#'@param seq_2 Numeric vector for seq_depth^2
#'@param seq_3 Numeric vector for seq_depth^3
#'@param seq_4 Numeric vector for seq_depth^4
#'@param wseq_8 Numeric value for sum(seq_depth^8 / varx_d), works for quantile/non-quantile
#'@param varx_d Numeric vector for diagonal elements of var1*var2, 1 if no quantile adjustment
#'@param sigma Numeric vector for estimated covariance
#'@param mu2 Numeric vector for estimated mu1*mu2
#'@param mu_sigma Numeric vector for estimated mu1*sigma2 + mu2 sigma1
#'@return Numeric value for tau estimation
#'@keywords internal
tau_sq_wls <- function(e_i, seq_2, seq_3, seq_4, wseq_8, varx_d, sigma, mu2, mu_sigma) {
  e_sig_eta<-(e_i^2-seq_2*sigma-seq_2*mu2-seq_3*mu_sigma)/varx_d
  tau<-sum(e_sig_eta*seq_4)/wseq_8
  return(tau)
}

#' Update GEE estimator Beta
#'
#' This function updates the GEE estimator Beta through iterations.
#' Assumes individual-level covariates only; uses only the first cell's design
#' matrix row per individual. For cell-level covariates use `Beta_update_cell_covar`.
#'
#'@param y_i Numeric vector for outcome
#'@param m_i Numeric matrix for design matrix
#'@param ind_cell List for matching individual (chr) and cells (chr)
#'@param seq_2 Numeric vector for seq_depth^2
#'@param seq_3 Numeric vector for seq_depth^3
#'@param seq_4 Numeric vector for seq_depth^4
#'@param sigma Numeric vector for estimated covariance
#'@param mu2 Numeric vector for estimated mu1*mu2
#'@param mu_sigma Numeric vector for estimated mu1*sigma2 + mu2 sigma1
#'@param eta Numeric value eta in working covariance
#'@param tau Numeric value tau in working covariance
#'@return List with `Beta` (updated coefficient vector) and `MVM` (GEE sandwich bread matrix)
#'@keywords internal
Beta_update <- function(y_i, m_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau) {
  MVM <- 0
  MVy <- 0
  for (i in seq_along(ind_cell)) {
    d_ic <- m_i[ind_cell[[i]][1], ] # only use the covariates of the first cell - can not coomodate cell level covariates
    y_ic <- y_i[ind_cell[[i]]]
    s_ic2 <- seq_2[ind_cell[[i]]]
    s_ic3 <- seq_3[ind_cell[[i]]]
    s_ic4 <- seq_4[ind_cell[[i]]]
    sigma_ij <- sigma[ind_cell[[i]][1]]
    mu2_ij <- mu2[ind_cell[[i]][1]]
    mu_sigma_ij <- mu_sigma[ind_cell[[i]][1]]
    w_i <- 1 / (s_ic2 * sigma_ij + s_ic2 * mu2_ij + s_ic3 * mu_sigma_ij +s_ic4 * tau)
    b_i <- as.vector(eta / (1 + eta * w_i %*% s_ic4))
    w_s4 <- t(w_i) %*% s_ic4
    y_w_s2 <- t(y_ic) %*% (w_i * s_ic2)
    MVM <- MVM + as.numeric(w_s4 - b_i * (w_s4)^2) * d_ic %*% t(d_ic)
    MVy <- MVy + as.numeric(y_w_s2 - b_i * w_s4 * y_w_s2) * d_ic
  }
  return(list(Beta = solve(MVM) %*% MVy, MVM = MVM))
}

#' Update GEE estimator Beta (cell-level covariates version)
#'
#' This function updates the GEE estimator Beta through iterations.
#' Supports cell-level covariates by constructing the full inverse-covariance
#' matrix V_i per individual, which is slower than `Beta_update`.
#'
#'@param y_i Numeric vector for outcome
#'@param M_i Numeric matrix for design matrix (scaled by seq_depth)
#'@param ind_cell List for matching individual (chr) and cells (chr)
#'@param seq_2 Numeric vector for seq_depth^2
#'@param seq_3 Numeric vector for seq_depth^3
#'@param seq_4 Numeric vector for seq_depth^4
#'@param sigma Numeric vector for estimated covariance
#'@param mu2 Numeric vector for estimated mu1*mu2
#'@param mu_sigma Numeric vector for estimated mu1*sigma2 + mu2 sigma1
#'@param eta Numeric value eta in working covariance
#'@param tau Numeric value tau in working covariance
#'@return List with `Beta` (updated coefficient vector) and `MVM` (GEE sandwich bread matrix)
#'@keywords internal
Beta_update_cell_covar <- function(y_i, M_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau) {
  MVM <- 0
  MVy <- 0
  for (i in seq_along(ind_cell)) {
    M_ic<-M_i[ind_cell[[i]],]
    y_ic<-y_i[ind_cell[[i]]]
    s_ic2<-seq_2[ind_cell[[i]]]
    s_ic3 <- seq_3[ind_cell[[i]]]
    s_ic4<-seq_4[ind_cell[[i]]]
    sigma_ij <- sigma[ind_cell[[i]]]
    mu2_ij <- mu2[ind_cell[[i]]]
    mu_sigma_ij <- mu_sigma[ind_cell[[i]]]
    w_i <- 1 / (s_ic2 * sigma_ij + s_ic2 * mu2_ij + s_ic3 * mu_sigma_ij +s_ic4 * tau)
    b_i <- as.vector(eta / (1 + eta * w_i %*% s_ic4))
    V_i<-diag(w_i)-b_i*(s_ic2*w_i)%*%t(s_ic2*w_i)
    MVM<-MVM+t(M_ic)%*%V_i%*%M_ic
    MVy<-MVy+t(M_ic)%*%V_i%*%y_ic
  }
  return(list(Beta = solve(MVM) %*% MVy, MVM = MVM))
}

#' Compute variance of GEE estimator Beta
#'
#' Computes the sandwich variance estimator for the GEE coefficients Beta.
#'
#'@param e_i Numeric vector for residual
#'@param M_i Numeric matrix for design matrix (scaled by seq_depth)
#'@param ind_cell List for matching individual (chr) and cells (chr)
#'@param seq_2 Numeric vector for seq_depth^2
#'@param seq_3 Numeric vector for seq_depth^3
#'@param seq_4 Numeric vector for seq_depth^4
#'@param sigma Numeric vector for estimated covariance
#'@param mu2 Numeric vector for estimated mu1*mu2
#'@param mu_sigma Numeric vector for estimated mu1*sigma2 + mu2 sigma1
#'@param eta Numeric value eta in working covariance
#'@param tau Numeric value tau in working covariance
#'@param MVM Matrix for GEE sandwich bread element (from `Beta_update` or `Beta_update_cell_covar`)
#'@return Variance-covariance matrix of Beta (sandwich estimator)
#'@keywords internal
compute_V_beta <- function(e_i, M_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau, MVM) {
  MVe2 <- 0
  for (i in seq_along(ind_cell)) {
    M_ic <- if (length(ind_cell[[i]]) == 1) t(as.matrix(M_i[ind_cell[[i]], ])) else M_i[ind_cell[[i]], ]
    e_ic <- e_i[ind_cell[[i]]]
    s_ic2 <- seq_2[ind_cell[[i]]]
    s_ic3 <- seq_3[ind_cell[[i]]]
    s_ic4 <- seq_4[ind_cell[[i]]]
    sigma_ij <- sigma[ind_cell[[i]]]
    mu2_ij <- mu2[ind_cell[[i]]]
    mu_sigma_ij <- mu_sigma[ind_cell[[i]][1]]
    w_i <- 1 / (s_ic2 * sigma_ij + s_ic2 * mu2_ij + s_ic3 * mu_sigma_ij +s_ic4 * tau)
    b_i <- as.vector(eta / (1 + eta * w_i %*% s_ic4))
    V_i <- if (length(ind_cell[[i]]) == 1) {
      matrix(w_i - b_i * (s_ic2 * w_i)^2, 1, 1)
    } else {
      diag(w_i) - b_i * (s_ic2 * w_i) %*% t(s_ic2 * w_i)
    }
    MVe2 <- MVe2 + t(M_ic) %*% V_i %*% e_ic %*% t(e_ic) %*% V_i %*% M_ic
  }
  return(solve(MVM) %*% MVe2 %*% solve(MVM))
}

#' Compute the 25th and 75th quantile of weights for WLS of eta and tau
#'
#' Computes the 25th and 75th quantiles of the outer-product weight matrix
#' (var1 * var2) across all cell pairs within each individual. Used to clip
#' extreme weights when `quantile_adj = TRUE`.
#'
#'@param ind_cell List for matching individual (chr) and cells (chr)
#'@param var1 Numeric vector for estimated variance of gene1
#'@param var2 Numeric vector for estimated variance of gene2
#'@return List with `q1` (25th percentile) and `q3` (75th percentile) of the weight matrix entries
#'@keywords internal
compute_quantile<-function(ind_cell, var1, var2){
  varx<-c()
  for (i in seq_along(ind_cell)){
    varx1 <- var1[ind_cell[[i]]] # weight based on gene1
    varx2 <- var2[ind_cell[[i]]] # weight based on gene2
    var <- as.vector(outer(varx1*varx2,varx1*varx2))
    varx<-c(varx,var)
  }
  q1<-stats::quantile(as.vector(varx), probs = 0.25)
  q3<-stats::quantile(as.vector(varx), probs = 0.75)
  return(list(q1 = q1, q3 = q3))
}

#' Co-eQTL Mapping Using Pure R
#'
#' Tests whether a genetic variant affects the co-expression level between two
#' genes using single-cell RNA sequencing data. Estimation is based on a
#' Generalized Estimating Equations (GEE) framework with Iteratively Reweighted
#' Least Squares (IRLS). This is the pure R implementation; see
#' [CORE_QTL_wls_cpp()] for the faster Rcpp version.
#'
#'@param X Numeric matrix: scRNA-seq raw counts for the tested gene pair (n_cell x 2).
#'  Row names must be cell IDs matching `Bar$cell_ID`.
#'@param Geno Numeric matrix: genotype dosage (0/1/2) for all individuals (n_ind x 1).
#'  Row names must be individual IDs matching `Bar$ind_ID`.
#'@param Bar Data frame: barcode table linking cells to individuals (n_cell x 2).
#'  Must have columns `ind_ID` and `cell_ID`.
#'@param seq_depth Numeric matrix: total sequencing depth (library size) per cell (n_cell x 1).
#'  Should reflect the full transcriptome depth, not just the counts in `X`.
#'@param Covar Numeric data frame: individual-level covariates to adjust for, e.g. age,
#'  sex, ancestry PCs (n_ind x n_covariates). Optional.
#'@param Cell_covar Numeric data frame: cell-level covariates to adjust for, e.g. batch
#'  or quality metrics (n_cell x n_covariates). Optional. Slower than `Covar` as it
#'  requires constructing the full per-individual covariance matrix.
#'@param quantile_adj Logical: whether to clip extreme working-covariance weights to
#'  the 25th–75th percentile range. Useful when variance weights are highly skewed
#'  (e.g., heterogeneous cell populations). Default `FALSE`.
#'@param converge_crt Numeric: convergence threshold on the relative change in Beta
#'  between iterations. Default `1e-5`.
#'@param max_iter Integer: maximum number of IRLS iterations before stopping. Default `15`.
#'@param scale Logical: whether to standardize the genotype and covariate columns of
#'  the design matrix. Default `TRUE`.
#'@returns A one-row data frame with the following columns:
#'\describe{
#'   \item{Beta0}{Baseline co-expression estimate (intercept)}
#'   \item{Beta1}{Change in co-expression per unit increase in genotype dosage}
#'   \item{Var0}{Sandwich variance estimate for Beta0}
#'   \item{Var1}{Sandwich variance estimate for Beta1}
#'   \item{Cov}{Sandwich covariance between Beta0 and Beta1}
#'   \item{z_stat}{Test statistic for Beta1 = 0; convert to p-value with
#'     `2 * pnorm(-abs(z_stat))`}
#'   \item{conv}{Logical; `TRUE` if IRLS converged within `max_iter` iterations}
#' }
#'@details
#' Mean and variance estimates for each gene are obtained from [CSCORE::CSCORE_IRLS_cpp()].
#' The GEE working covariance accounts for both within-cell variance (via `tau`) and
#' between-cell correlation within an individual (via `eta`). Both parameters are
#' estimated by weighted least squares at each iteration.
#'
#' Use `quantile_adj = TRUE` if you observe unstable convergence or extreme
#' variance weight values, which can occur with very heterogeneous cell populations.
#'
#' For large datasets, prefer [CORE_QTL_wls_cpp()] which implements the inner
#' IRLS loop in C++ (RcppArmadillo) for substantially faster runtimes.
#'@examples
#' \dontrun{
#' set.seed(42)
#' n_ind <- 30; n_cell_per_ind <- 50; n_cell <- n_ind * n_cell_per_ind
#'
#' Bar <- data.frame(
#'   ind_ID  = rep(paste0("ind", 1:n_ind), each = n_cell_per_ind),
#'   cell_ID = paste0("cell", 1:n_cell)
#' )
#' seq_depth <- matrix(rpois(n_cell, lambda = 2000), ncol = 1,
#'                     dimnames = list(Bar$cell_ID, "depth"))
#' X <- matrix(rpois(n_cell * 2, lambda = 3), nrow = n_cell, ncol = 2,
#'             dimnames = list(Bar$cell_ID, c("GeneA", "GeneB")))
#' Geno <- matrix(sample(0:2, n_ind, replace = TRUE), ncol = 1,
#'                dimnames = list(paste0("ind", 1:n_ind), "SNP1"))
#'
#' result <- CORE_QTL_wls_R(X, Geno, Bar, seq_depth)
#' # Convert z_stat to two-sided p-value
#' result$pval <- 2 * pnorm(-abs(result$z_stat))
#' print(result)
#' }
#'@export
CORE_QTL_wls_R <- function(X, Bar, seq_depth, Geno = NULL, Covar = NULL, Cell_covar = NULL, quantile_adj = FALSE, converge_crt = 1e-5, max_iter = 15, scale = TRUE) {

  n_cell = nrow(Bar) # total number of cells
  n_gene = ncol(X)
  n_ind = length(unique(Bar[,1]))
  # match Geno with Bar$ind_ID
  if (!is.null(Geno)){
    ind_match <- match(unique(Bar$ind_ID), rownames(Geno))
    Geno <- Geno[ind_match, ]
    if (!is.null(Covar)){Covar<-as.matrix(Covar[ind_match, ])}
  }else{
    if (!is.null(Covar)){
      ind_match <- match(unique(Bar$ind_ID), rownames(Covar))
      Covar<-as.data.frame(Covar[ind_match, ])}
  }
  # group X from the same individual together and reorder seq_depth
  cell_match <- match(Bar$cell_ID, rownames(X))
  X <- X[cell_match, ]
  if (!is.null(Cell_covar)){Cell_covar<-as.data.frame(Cell_covar[cell_match, ])}
  seq_depth<-as.vector(seq_depth[,1])
  seq_depth <- seq_depth[cell_match]

  # get a matching list of indexes and order it by indexes
  ind_cell<- split(seq_along(cell_match), Bar$ind_ID)
  ind_cell <- ind_cell[order(sapply(ind_cell, min))]
  # match genotypes
  seq_2<-seq_depth^2
  seq_3<-seq_depth^3
  seq_4<-seq_depth^4

  # dimension check
  if(nrow(X) != length(seq_depth)){
    stop('The length of the sequencing depth must match the number of cells.')
  }
  if(!identical(rownames(X), Bar$cell_ID)){
    X <- X[rownames(X) %in% Bar$cell_ID, , drop = FALSE]
    Bar <- Bar[Bar$cell_ID %in% rownames(X), , drop = FALSE]
  } # match the cells in barcode and X if they are not matched
  if(!is.null(Geno)){
    if(length(unique(Bar$ind_ID))!=length(Geno)){
      stop('# of subject of genotype need to match # of subject in scRNA-seq.')
    }
  }

  #total cov estimator
  n_ind_cell <- sapply(ind_cell, length)

  # prepare M_i/m_i
  if(!is.null(Geno)){
    m_i <- as.matrix(cbind(rep(1, n_cell),rep(Geno, times= n_ind_cell)))
  }else{m_i <- as.matrix(rep(1, n_cell)) }

  if (!is.null(Covar)) {
    m_i <- as.matrix(cbind(m_i, Covar[rep(1:nrow(Covar), times = n_ind_cell), ]))
  }
  if (!is.null(Cell_covar)) {
    m_i <- as.matrix(cbind(m_i, Cell_covar))
  }
  if(scale== TRUE && ncol(m_i) > 1){
    m_i[,-1]<-scale(m_i[, -1], center = TRUE, scale = TRUE)
  }
  M_i <- as.matrix(seq_2*m_i)

  mu_sig<-CSCORE::CSCORE_IRLS_cpp(X, seq_depth, m_i[,-1], return_all = TRUE)
  mu_exp<-m_i%*%mu_sig$mu_beta
  sig_ij<-m_i%*%mu_sig$sigma2_beta

  # prepare other parameters
  X_centered<-X-mu_exp*seq_depth
  y_i<-X_centered[,1]*X_centered[,2]
  mu2<-mu_exp[,1]*mu_exp[,2]
  mu_sigma<-mu_exp[,1]*sig_ij[,2]+mu_exp[,2]*sig_ij[,1]

  # get estimator beta
  Beta_0<-solve(t(M_i)%*% M_i)%*%t(M_i)%*%y_i

  # prepare the variance estimates for 2 genes
  var1<-seq_2*sig_ij[,1]+seq_depth*mu_exp[,1]
  var2<-seq_2*sig_ij[,2]+seq_depth*mu_exp[,2]

  if (all(is.na(var1)) && all(is.na(var2))) {
    var1 <- var2 <- rep(1, length(seq_depth))
  }
  varx_d <-var1^2*var2^2 # WLS weight for tau and (diagnal-only)
  if (quantile_adj){
    quants<-compute_quantile(ind_cell, var1, var2)
    q1 <-quants$q1
    q3 <-quants$q3
    varx_d<-pmax(pmin(varx_d, q3), q1) # adjusting for quantiles of weights (tau_sq_wls)
  }

  wseq_8 <- sum(seq_depth^8 / varx_d)

  Beta <- Beta_0
  delta <- Inf
  j <- 0
  # IRLS to get the GEE estimate of Beta
  while (delta > converge_crt && j <= max_iter) {
    sigma <- m_i %*% Beta
    e_i <- y_i - M_i %*% Beta

    eta <- eta_sq_wls(e_i, ind_cell, seq_2, seq_4, var1 ,var2, quantile_adj, q1, q3)
    tau<-tau_sq_wls(e_i, seq_2, seq_3, seq_4, wseq_8, varx_d, sigma, mu2, mu_sigma) - eta

    if(!is.null(Cell_covar)){
      beta_out <- Beta_update_cell_covar(y_i, M_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau)
    }else{
      beta_out <- Beta_update(y_i, m_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau)
    }
    Beta_new <- beta_out$Beta

    delta <- sqrt(sum((Beta_new - Beta)^2) / sum(Beta^2))
    if (is.na(delta)) {
      print(eta); print(tau); print(Beta_new)
      break
    }

    Beta <- Beta_new
    j <- j + 1

  }

  if (j == max_iter+1) {
    print(paste("Failed to converge for",colnames(X)[1], "and", colnames(X)[2], "after", max_iter, "iterations."))
  }

  sigma <- m_i %*% Beta
  e_i <- y_i - M_i %*% Beta
  V_beta <- compute_V_beta(e_i, M_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau, beta_out$MVM)

  if(!is.null(Geno)){
    res<-data.frame(
      Beta0 = Beta[1],
      Beta1 = Beta[2],
      Var0 = V_beta[1, 1],
      Var1 = V_beta[2, 2],
      Cov = V_beta[1, 2],
      z_stat = Beta[2] / sqrt(V_beta[2, 2]),
      conv = j <= max_iter
    )
  }else{
    res<-data.frame(
      Beta0 = Beta[1],
      Var0 = V_beta[1, 1],
      z_stat = Beta[1] / sqrt(V_beta[1, 1]),
      conv = j <= max_iter
    )
  }
  return(res)
}

#' Co-eQTL Mapping Using Rcpp (Recommended)
#'
#' Tests whether a genetic variant affects the co-expression level between two
#' genes using single-cell RNA sequencing data. Estimation is based on a
#' Generalized Estimating Equations (GEE) framework with Iteratively Reweighted
#' Least Squares (IRLS). The inner IRLS loop is implemented in C++
#' (RcppArmadillo) for substantially faster runtimes than [CORE_QTL_wls_R()].
#'
#'@param X Numeric matrix: scRNA-seq raw counts for the tested gene pair (n_cell x 2).
#'  Row names must be cell IDs matching `Bar$cell_ID`.
#'@param Geno Numeric matrix: genotype dosage (0/1/2) for all individuals (n_ind x 1).
#'  Row names must be individual IDs matching `Bar$ind_ID`.
#'@param Bar Data frame: barcode table linking cells to individuals (n_cell x 2).
#'  Must have columns `ind_ID` and `cell_ID`.
#'@param seq_depth Numeric matrix: total sequencing depth (library size) per cell (n_cell x 1).
#'  Should reflect the full transcriptome depth, not just the counts in `X`.
#'@param Covar Numeric data frame: individual-level covariates to adjust for, e.g. age,
#'  sex, ancestry PCs (n_ind x n_covariates). Optional.
#'@param Cell_covar Numeric data frame: cell-level covariates to adjust for, e.g. batch
#'  or quality metrics (n_cell x n_covariates). Optional. Slower than `Covar` as it
#'  requires constructing the full per-individual covariance matrix.
#'@param quantile_adj Logical: whether to clip extreme working-covariance weights to
#'  the 25th–75th percentile range. Useful when variance weights are highly skewed
#'  (e.g., heterogeneous cell populations). Default `FALSE`.
#'@param converge_crt Numeric: convergence threshold on the relative change in Beta
#'  between iterations. Default `1e-5`.
#'@param max_iter Integer: maximum number of IRLS iterations before stopping. Default `15`.
#'@param scale Logical: whether to standardize the genotype and covariate columns of
#'  the design matrix. Default `TRUE`.
#'@returns A one-row data frame with the following columns:
#'\describe{
#'   \item{Beta0}{Baseline co-expression estimate (intercept)}
#'   \item{Beta1}{Change in co-expression per unit increase in genotype dosage}
#'   \item{Var0}{Sandwich variance estimate for Beta0}
#'   \item{Var1}{Sandwich variance estimate for Beta1}
#'   \item{Cov}{Sandwich covariance between Beta0 and Beta1}
#'   \item{z_stat}{Test statistic for Beta1 = 0; convert to p-value with
#'     `2 * pnorm(-abs(z_stat))`}
#'   \item{conv}{Logical; `TRUE` if IRLS converged within `max_iter` iterations}
#' }
#'@details
#' Mean and variance estimates for each gene are obtained from [CSCORE::CSCORE_IRLS_cpp()].
#' The GEE working covariance accounts for both within-cell variance (via `tau`) and
#' between-cell correlation within an individual (via `eta`). Both parameters are
#' estimated by weighted least squares at each iteration.
#'
#' Use `quantile_adj = TRUE` if you observe unstable convergence or extreme
#' variance weight values, which can occur with very heterogeneous cell populations.
#'
#' For debugging or environments where Rcpp compilation is unavailable, use
#' [CORE_QTL_wls_R()] instead. Both functions accept identical arguments and
#' return identical output.
#'@examples
#' \dontrun{
#' set.seed(42)
#' n_ind <- 30; n_cell_per_ind <- 50; n_cell <- n_ind * n_cell_per_ind
#'
#' Bar <- data.frame(
#'   ind_ID  = rep(paste0("ind", 1:n_ind), each = n_cell_per_ind),
#'   cell_ID = paste0("cell", 1:n_cell)
#' )
#' seq_depth <- matrix(rpois(n_cell, lambda = 2000), ncol = 1,
#'                     dimnames = list(Bar$cell_ID, "depth"))
#' X <- matrix(rpois(n_cell * 2, lambda = 3), nrow = n_cell, ncol = 2,
#'             dimnames = list(Bar$cell_ID, c("GeneA", "GeneB")))
#' Geno <- matrix(sample(0:2, n_ind, replace = TRUE), ncol = 1,
#'                dimnames = list(paste0("ind", 1:n_ind), "SNP1"))
#'
#' result <- CORE_QTL_wls_cpp(X, Geno, Bar, seq_depth)
#' # Convert z_stat to two-sided p-value
#' result$pval <- 2 * pnorm(-abs(result$z_stat))
#' print(result)
#' }
#'@export
CORE_QTL_wls_cpp <- function(X, Bar, seq_depth, Geno = NULL, Covar = NULL, Cell_covar = NULL, quantile_adj = FALSE, converge_crt = 1e-5, max_iter = 15, scale = TRUE) {

  n_cell = nrow(Bar) # total number of cells
  n_gene = ncol(X)
  n_ind = length(unique(Bar[,1]))
  # match Geno with Bar$ind_ID
  if (!is.null(Geno)){
    ind_match <- match(unique(Bar$ind_ID), rownames(Geno))
    Geno <- Geno[ind_match, ]
    if (!is.null(Covar)){Covar<-as.matrix(Covar[ind_match, ])}
  }else{
    if (!is.null(Covar)){
      ind_match <- match(unique(Bar$ind_ID), rownames(Covar))
      Covar<-as.data.frame(Covar[ind_match, ])}
  }
  # group X from the same individual together and reorder seq_depth
  cell_match <- match(Bar$cell_ID, rownames(X))
  X <- X[cell_match, ]
  if (!is.null(Cell_covar)){Cell_covar<-as.data.frame(Cell_covar[cell_match, ])}
  seq_depth<-as.vector(seq_depth[,1])
  seq_depth <- seq_depth[cell_match]

  # get a matching list of indexes and order it by indexes
  ind_cell<- split(seq_along(cell_match), Bar$ind_ID)
  ind_cell <- ind_cell[order(sapply(ind_cell, min))]
  # match genotypes
  seq_2<-seq_depth^2
  seq_3<-seq_depth^3
  seq_4<-seq_depth^4

  # dimension check
  if(nrow(X) != length(seq_depth)){
    stop('The length of the sequencing depth must match the number of cells.')
  }
  if(!identical(rownames(X), Bar$cell_ID)){
    X <- X[rownames(X) %in% Bar$cell_ID, , drop = FALSE]
    Bar <- Bar[Bar$cell_ID %in% rownames(X), , drop = FALSE]
  } # match the cells in barcode and X if they are not matched
  if(!is.null(Geno)){
    if(length(unique(Bar$ind_ID))!=length(Geno)){
      stop('# of subject of genotype need to match # of subject in scRNA-seq.')
    }
  }

  #total cov estimator
  n_ind_cell <- sapply(ind_cell, length)

  # prepare M_i/m_i
  if(!is.null(Geno)){
    m_i <- as.matrix(cbind(rep(1, n_cell),rep(Geno, times= n_ind_cell)))
  }else{m_i <- as.matrix(rep(1, n_cell)) }
  if (!is.null(Covar)) {
    m_i <- as.matrix(cbind(m_i, Covar[rep(1:nrow(Covar), times = n_ind_cell), ]))
  }
  if (!is.null(Cell_covar)) {
    m_i <- as.matrix(cbind(m_i, Cell_covar))
  }
  if(scale == TRUE && ncol(m_i) > 1){
    m_i[,-1]<-scale(m_i[, -1], center = TRUE, scale = TRUE)
  }
  M_i <- as.matrix(seq_2*m_i)

  mu_sig<-CSCORE::CSCORE_IRLS_cpp(as.matrix(X), seq_depth, m_i[,-1], return_all = TRUE)
  mu_exp<-m_i%*%mu_sig$mu_beta
  sig_ij<-m_i%*%mu_sig$sigma2_beta

  # prepare other parameters
  X_centered<-X-mu_exp*seq_depth
  y_i<-X_centered[,1]*X_centered[,2]
  mu2<-mu_exp[,1]*mu_exp[,2]
  mu_sigma<-mu_exp[,1]*sig_ij[,2]+mu_exp[,2]*sig_ij[,1]

  # get estimator beta
  Beta_0<-solve(t(M_i)%*% M_i)%*%t(M_i)%*%y_i

  # prepare the variance estimates for 2 genes
  var1<-seq_2*sig_ij[,1]+seq_depth*mu_exp[,1]
  var2<-seq_2*sig_ij[,2]+seq_depth*mu_exp[,2]

  if (all(is.na(var1)) && all(is.na(var2))) {
    var1 <- var2 <- rep(1, length(seq_depth))
  }
  varx_d <-var1^2*var2^2 # WLS weight for tau and omega (diagnal-only)
  if (quantile_adj){
    quants<-compute_quantile_cpp(ind_cell, var1, var2)
    q1 <-quants$q1
    q3 <-quants$q3
    varx_d<-pmax(pmin(varx_d, q3), q1) # adjusting for quantiles of weights (tau_omega_wls)
  }

  wseq_8 <- sum(seq_depth^8 / varx_d)

  Beta <- Beta_0
  delta <- Inf
  j <- 0
  # IRLS to get the GEE estimate of Beta
  while (delta > converge_crt && j <= max_iter) {
    sigma <- m_i %*% Beta
    e_i <- y_i - M_i %*% Beta
    if(quantile_adj){
      eta <- eta_sq_wls_cpp(e_i, ind_cell, seq_2, seq_4, var1 ,var2, quantile_adj, q1, q3)
    } else{
      eta <- eta_sq_wls_cpp(e_i, ind_cell, seq_2, seq_4, var1 ,var2, quantile_adj)
    }
    tau<-tau_sq_wls_cpp(e_i, seq_2, seq_3, seq_4, wseq_8, varx_d, sigma, mu2, mu_sigma) -eta

    if(!is.null(Cell_covar)){
      beta_out <- Beta_update_cell_covar_cpp(y_i, M_i, ind_cell, seq_2,seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau)
    }else{
      beta_out <- Beta_update_cpp(y_i, m_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau)
    }
    Beta_new <- beta_out$Beta

    delta <- sqrt(sum((Beta_new - Beta)^2) / sum(Beta^2))
    if (is.na(delta)) {
      print(eta); print(tau); print(Beta_new)
      break
    }

    Beta <- Beta_new
    j <- j + 1
  }

  if (j == max_iter+1) {
    print(paste("Failed to converge for",colnames(X)[1], "and", colnames(X)[2], "after", max_iter, "iterations."))
  }

  sigma <- m_i %*% Beta
  e_i <- y_i - M_i %*% Beta
  V_beta <- compute_V_beta_cpp(e_i, M_i,ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau,  beta_out$MVM)

  if(!is.null(Geno)){
    res<-data.frame(
      Beta0 = Beta[1],
      Beta1 = Beta[2],
      Var0 = V_beta[1, 1],
      Var1 = V_beta[2, 2],
      Cov = V_beta[1, 2],
      z_stat = Beta[2] / sqrt(V_beta[2, 2]),
      conv = j <= max_iter
    )
  }else{
    res<-data.frame(
      Beta0 = Beta[1],
      Var0 = V_beta[1, 1],
      z_stat = Beta[1] / sqrt(V_beta[1, 1]),
      conv = j <= max_iter
    )
  }
   return(res)
}

#' Co-expression testing
#'
#' Tests whether the co-expression level between two genes is significant using
#'single-cell RNA sequencing data. Estimation is based on a
#' Generalized Estimating Equations (GEE) framework with Iteratively Reweighted
#' Least Squares (IRLS). This is the pure R implementation; see
#'
#'@param X Numeric matrix: scRNA-seq raw counts for the tested gene pair (n_cell x 2).
#'  Row names must be cell IDs matching `Bar$cell_ID`.
#'@param Bar Data frame: barcode table linking cells to individuals (n_cell x 2).
#'  Must have columns `ind_ID` and `cell_ID`.
#'@param seq_depth Numeric matrix: total sequencing depth (library size) per cell (n_cell x 1).
#'  Should reflect the full transcriptome depth, not just the counts in `X`.
#'@param Covar Numeric data frame: individual-level covariates to adjust for, e.g. age,
#'  sex, ancestry PCs (n_ind x n_covariates). Optional.
#'@param Cell_covar Numeric data frame: cell-level covariates to adjust for, e.g. batch
#'  or quality metrics (n_cell x n_covariates). Optional. Slower than `Covar` as it
#'  requires constructing the full per-individual covariance matrix.
#'@param quantile_adj Logical: whether to clip extreme working-covariance weights to
#'  the 25th–75th percentile range. Useful when variance weights are highly skewed
#'  (e.g., heterogeneous cell populations). Default `FALSE`.
#'@param converge_crt Numeric: convergence threshold on the relative change in Beta
#'  between iterations. Default `1e-5`.
#'@param max_iter Integer: maximum number of IRLS iterations before stopping. Default `15`.
#'@param scale Logical: whether to standardize the genotype and covariate columns of
#'  the design matrix. Default `TRUE`.
#'@returns A one-row data frame with the following columns:
#'\describe{
#'   \item{Beta0}{Baseline co-expression estimate (intercept)}
#'   \item{Var0}{Sandwich variance estimate for Beta0}
#'   \item{z_stat}{Test statistic for Beta0 = 0; convert to p-value with
#'     `2 * pnorm(-abs(z_stat))`}
#'   \item{conv}{Logical; `TRUE` if IRLS converged within `max_iter` iterations}
#' }
#'@details
#' Mean and variance estimates for each gene are obtained from [CSCORE::CSCORE_IRLS_cpp()].
#' The GEE working covariance accounts for both within-cell variance (via `tau`) and
#' between-cell correlation within an individual (via `eta`). Both parameters are
#' estimated by weighted least squares at each iteration.
#'
#' Use `quantile_adj = TRUE` if you observe unstable convergence or extreme
#' variance weight values, which can occur with very heterogeneous cell populations.
#'@examples
#' \dontrun{
#' set.seed(42)
#' n_ind <- 30; n_cell_per_ind <- 50; n_cell <- n_ind * n_cell_per_ind
#'
#' Bar <- data.frame(
#'   ind_ID  = rep(paste0("ind", 1:n_ind), each = n_cell_per_ind),
#'   cell_ID = paste0("cell", 1:n_cell)
#' )
#' seq_depth <- matrix(rpois(n_cell, lambda = 2000), ncol = 1,
#'                     dimnames = list(Bar$cell_ID, "depth"))
#' X <- matrix(rpois(n_cell * 2, lambda = 3), nrow = n_cell, ncol = 2,
#'             dimnames = list(Bar$cell_ID, c("GeneA", "GeneB")))
#'
#' result <- CORE_QTL_wls_R(X,  Bar, seq_depth)
#' # Convert z_stat to two-sided p-value
#' result$pval <- 2 * pnorm(-abs(result$z_stat))
#' print(result)
#' }
#'@export
CORE_QTL_int_R <- function(X, Bar, seq_depth, Covar = NULL, Cell_covar = NULL, quantile_adj = FALSE, converge_crt = 1e-5, max_iter = 15, scale = TRUE) {

  n_cell = nrow(Bar) # total number of cells
  n_gene = ncol(X)
  n_ind = length(unique(Bar[,1]))
  # match Covar with Bar$ind_ID if there is
  if (!is.null(Covar)){
    ind_match <- match(unique(Bar$ind_ID), rownames(Covar))
    Covar<-as.data.frame(Covar[ind_match, ])}
  # group X from the same individual together and reorder seq_depth
  cell_match <- match(Bar$cell_ID, rownames(X))
  X <- X[cell_match, ]
  if (!is.null(Cell_covar)){Cell_covar<-as.data.frame(Cell_covar[cell_match, ])}
  seq_depth<-as.vector(seq_depth[,1])
  seq_depth <- seq_depth[cell_match]

  # get a matching list of indexes and order it by indexes
  ind_cell<- split(seq_along(cell_match), Bar$ind_ID)
  ind_cell <- ind_cell[order(sapply(ind_cell, min))]
  # match genotypes
  seq_2<-seq_depth^2
  seq_3<-seq_depth^3
  seq_4<-seq_depth^4

  # dimension check
  if(nrow(X) != length(seq_depth)){
    stop('The length of the sequencing depth must match the number of cells.')
  }
  if(!identical(rownames(X), Bar$cell_ID)){
    X <- X[rownames(X) %in% Bar$cell_ID, , drop = FALSE]
    Bar <- Bar[Bar$cell_ID %in% rownames(X), , drop = FALSE]
  } # match the cells in barcode and X if they are not matched

  #total cov estimator
  n_ind_cell <- sapply(ind_cell, length)

  # prepare M_i/m_i
  m_i <- as.matrix(rep(1, n_cell))
  if (!is.null(Covar)) {
    m_i <- as.matrix(cbind(m_i, Covar[rep(1:nrow(Covar), times = n_ind_cell), ]))
  }
  if (!is.null(Cell_covar)) {
    m_i <- as.matrix(cbind(m_i, Cell_covar))
  }
  if(scale== TRUE && ncol(m_i) > 1){
    m_i[,-1]<-scale(m_i[, -1], center = TRUE, scale = TRUE)
  }
  M_i <- as.matrix(seq_2*m_i)

  mu_sig<-CSCORE::CSCORE_IRLS_cpp(X, seq_depth, m_i[,-1], return_all = TRUE)
  mu_exp<-m_i%*%mu_sig$mu_beta
  sig_ij<-m_i%*%mu_sig$sigma2_beta

  # prepare other parameters
  X_centered<-X-mu_exp*seq_depth
  y_i<-X_centered[,1]*X_centered[,2]
  mu2<-mu_exp[,1]*mu_exp[,2]
  mu_sigma<-mu_exp[,1]*sig_ij[,2]+mu_exp[,2]*sig_ij[,1]

  # get estimator beta
  Beta_0<-solve(t(M_i)%*% M_i)%*%t(M_i)%*%y_i

  # prepare the variance estimates for 2 genes
  var1<-seq_2*sig_ij[,1]+seq_depth*mu_exp[,1]
  var2<-seq_2*sig_ij[,2]+seq_depth*mu_exp[,2]

  if (all(is.na(var1)) && all(is.na(var2))) {
    var1 <- var2 <- rep(1, length(seq_depth))
  }
  varx_d <-var1^2*var2^2 # WLS weight for tau and (diagnal-only)
  if (quantile_adj){
    quants<-compute_quantile(ind_cell, var1, var2)
    q1 <-quants$q1
    q3 <-quants$q3
    varx_d<-pmax(pmin(varx_d, q3), q1) # adjusting for quantiles of weights (tau_sq_wls)
  }

  wseq_8 <- sum(seq_depth^8 / varx_d)

  Beta <- Beta_0
  delta <- Inf
  j <- 0
  # IRLS to get the GEE estimate of Beta
  while (delta > converge_crt && j <= max_iter) {
    sigma <- m_i %*% Beta
    e_i <- y_i - M_i %*% Beta

    eta <- eta_sq_wls(e_i, ind_cell, seq_2, seq_4, var1 ,var2, quantile_adj, q1, q3)
    tau<-tau_sq_wls(e_i, seq_2, seq_3, seq_4, wseq_8, varx_d, sigma, mu2, mu_sigma) - eta

    if(!is.null(Cell_covar)){
      beta_out <- Beta_update_cell_covar(y_i, M_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau)
    }else{
      beta_out <- Beta_update(y_i, m_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau)
    }
    Beta_new <- beta_out$Beta

    delta <- sqrt(sum((Beta_new - Beta)^2) / sum(Beta^2))
    if (is.na(delta)) {
      print(eta); print(tau); print(Beta_new)
      break
    }

    Beta <- Beta_new
    j <- j + 1

  }

  if (j == max_iter+1) {
    print(paste("Failed to converge for",colnames(X)[1], "and", colnames(X)[2], "after", max_iter, "iterations."))
  }

  sigma <- m_i %*% Beta
  e_i <- y_i - M_i %*% Beta
  V_beta <- compute_V_beta(e_i, M_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau, beta_out$MVM)

  data.frame(
    Beta0 = Beta[1],
    Var0 = V_beta[1, 1],
    z_stat = Beta[1] / sqrt(V_beta[1, 1]),
    conv = j <= max_iter
  )
}

#' Co-expression testing Using Rcpp (Recommended)
#'
#' Tests whether the co-expression level between two genes is significant
#' using single-cell RNA sequencing data. Estimation is based on a
#' Generalized Estimating Equations (GEE) framework with Iteratively Reweighted
#' Least Squares (IRLS). The inner IRLS loop is implemented in C++
#' (RcppArmadillo) for substantially faster runtimes than [CORE_QTL_wls_R()].
#'
#'@param X Numeric matrix: scRNA-seq raw counts for the tested gene pair (n_cell x 2).
#'  Row names must be cell IDs matching `Bar$cell_ID`.
#'@param Bar Data frame: barcode table linking cells to individuals (n_cell x 2).
#'  Must have columns `ind_ID` and `cell_ID`.
#'@param seq_depth Numeric matrix: total sequencing depth (library size) per cell (n_cell x 1).
#'  Should reflect the full transcriptome depth, not just the counts in `X`.
#'@param Covar Numeric data frame: individual-level covariates to adjust for, e.g. age,
#'  sex, ancestry PCs (n_ind x n_covariates). Optional.
#'@param Cell_covar Numeric data frame: cell-level covariates to adjust for, e.g. batch
#'  or quality metrics (n_cell x n_covariates). Optional. Slower than `Covar` as it
#'  requires constructing the full per-individual covariance matrix.
#'@param quantile_adj Logical: whether to clip extreme working-covariance weights to
#'  the 25th–75th percentile range. Useful when variance weights are highly skewed
#'  (e.g., heterogeneous cell populations). Default `FALSE`.
#'@param converge_crt Numeric: convergence threshold on the relative change in Beta
#'  between iterations. Default `1e-5`.
#'@param max_iter Integer: maximum number of IRLS iterations before stopping. Default `15`.
#'@param scale Logical: whether to standardize the genotype and covariate columns of
#'  the design matrix. Default `TRUE`.
#'@returns A one-row data frame with the following columns:
#'\describe{
#'   \item{Beta0}{Baseline co-expression estimate (intercept)}
#'   \item{Var0}{Sandwich variance estimate for Beta0}
#'   \item{z_stat}{Test statistic for Beta1 = 0; convert to p-value with
#'     `2 * pnorm(-abs(z_stat))`}
#'   \item{conv}{Logical; `TRUE` if IRLS converged within `max_iter` iterations}
#' }
#'@details
#' Mean and variance estimates for each gene are obtained from [CSCORE::CSCORE_IRLS_cpp()].
#' The GEE working covariance accounts for both within-cell variance (via `tau`) and
#' between-cell correlation within an individual (via `eta`). Both parameters are
#' estimated by weighted least squares at each iteration.
#'
#' Use `quantile_adj = TRUE` if you observe unstable convergence or extreme
#' variance weight values, which can occur with very heterogeneous cell populations.
#'
#' For debugging or environments where Rcpp compilation is unavailable, use
#' [CORE_QTL_wls_R()] instead. Both functions accept identical arguments and
#' return identical output.
#'@examples
#' \dontrun{
#' set.seed(42)
#' n_ind <- 30; n_cell_per_ind <- 50; n_cell <- n_ind * n_cell_per_ind
#'
#' Bar <- data.frame(
#'   ind_ID  = rep(paste0("ind", 1:n_ind), each = n_cell_per_ind),
#'   cell_ID = paste0("cell", 1:n_cell)
#' )
#' seq_depth <- matrix(rpois(n_cell, lambda = 2000), ncol = 1,
#'                     dimnames = list(Bar$cell_ID, "depth"))
#' X <- matrix(rpois(n_cell * 2, lambda = 3), nrow = n_cell, ncol = 2,
#'             dimnames = list(Bar$cell_ID, c("GeneA", "GeneB")))
#'
#' result <- CORE_QTL_wls_cpp(X, Bar, seq_depth)
#' # Convert z_stat to two-sided p-value
#' result$pval <- 2 * pnorm(-abs(result$z_stat))
#' print(result)
#' }
#'@export
CORE_QTL_int_cpp <- function(X, Bar, seq_depth, Covar = NULL, Cell_covar = NULL, quantile_adj = FALSE, converge_crt = 1e-5, max_iter = 15, scale = TRUE) {

  n_cell = nrow(Bar) # total number of cells
  n_gene = ncol(X)
  n_ind = length(unique(Bar[,1]))
  # match Geno with Bar$ind_ID
  ind_match <- match(unique(Bar$ind_ID), rownames(Geno))
  Geno <- Geno[ind_match, ]
  if (!is.null(Covar)){Covar<-as.matrix(Covar[ind_match, ])}
  # group X from the same individual together and reorder seq_depth
  cell_match <- match(Bar$cell_ID, rownames(X))
  X <- X[cell_match, ]
  if (!is.null(Cell_covar)){Cell_covar<-as.data.frame(Cell_covar[cell_match, ])}
  seq_depth<-as.vector(seq_depth[,1])
  seq_depth <- seq_depth[cell_match]

  # get a matching list of indexes and order it by indexes
  ind_cell<- split(seq_along(cell_match), Bar$ind_ID)
  ind_cell <- ind_cell[order(sapply(ind_cell, min))]
  # match genotypes
  seq_2<-seq_depth^2
  seq_3<-seq_depth^3
  seq_4<-seq_depth^4

  # dimension check
  if(nrow(X) != length(seq_depth)){
    stop('The length of the sequencing depth must match the number of cells.')
  }
  if(!identical(rownames(X), Bar$cell_ID)){
    X <- X[rownames(X) %in% Bar$cell_ID, , drop = FALSE]
    Bar <- Bar[Bar$cell_ID %in% rownames(X), , drop = FALSE]
  } # match the cells in barcode and X if they are not matched
  if(length(unique(Bar$ind_ID))!=length(Geno)){
    stop('# of subject of genotype need to match # of subject in scRNA-seq.')
  }

  #total cov estimator
  n_ind_cell <- sapply(ind_cell, length)

  # prepare M_i/m_i
  m_i <- as.matrix(cbind(rep(1, n_cell),rep(Geno, times= n_ind_cell)))
  if (!is.null(Covar)) {
    m_i <- as.matrix(cbind(m_i, Covar[rep(1:nrow(Covar), times = n_ind_cell), ]))
  }
  if (!is.null(Cell_covar)) {
    m_i <- as.matrix(cbind(m_i, Cell_covar))
  }
  if(scale == TRUE){
    m_i[,-1]<-scale(m_i[, -1], center = TRUE, scale = TRUE)
  }
  M_i <- as.matrix(seq_2*m_i)

  mu_sig<-CSCORE::CSCORE_IRLS_cpp(as.matrix(X), seq_depth, m_i[,-1], return_all = TRUE)
  mu_exp<-m_i%*%mu_sig$mu_beta
  sig_ij<-m_i%*%mu_sig$sigma2_beta

  # prepare other parameters
  X_centered<-X-mu_exp*seq_depth
  y_i<-X_centered[,1]*X_centered[,2]
  mu2<-mu_exp[,1]*mu_exp[,2]
  mu_sigma<-mu_exp[,1]*sig_ij[,2]+mu_exp[,2]*sig_ij[,1]

  # get estimator beta
  Beta_0<-solve(t(M_i)%*% M_i)%*%t(M_i)%*%y_i

  # prepare the variance estimates for 2 genes
  var1<-seq_2*sig_ij[,1]+seq_depth*mu_exp[,1]
  var2<-seq_2*sig_ij[,2]+seq_depth*mu_exp[,2]

  if (all(is.na(var1)) && all(is.na(var2))) {
    var1 <- var2 <- rep(1, length(seq_depth))
  }
  varx_d <-var1^2*var2^2 # WLS weight for tau and omega (diagnal-only)
  if (quantile_adj){
    quants<-compute_quantile_cpp(ind_cell, var1, var2)
    q1 <-quants$q1
    q3 <-quants$q3
    varx_d<-pmax(pmin(varx_d, q3), q1) # adjusting for quantiles of weights (tau_omega_wls)
  }

  wseq_8 <- sum(seq_depth^8 / varx_d)

  Beta <- Beta_0
  delta <- Inf
  j <- 0
  # IRLS to get the GEE estimate of Beta
  while (delta > converge_crt && j <= max_iter) {
    sigma <- m_i %*% Beta
    e_i <- y_i - M_i %*% Beta
    if(quantile_adj){
      eta <- eta_sq_wls_cpp(e_i, ind_cell, seq_2, seq_4, var1 ,var2, quantile_adj, q1, q3)
    } else{
      eta <- eta_sq_wls_cpp(e_i, ind_cell, seq_2, seq_4, var1 ,var2, quantile_adj)
    }
    tau<-tau_sq_wls_cpp(e_i, seq_2, seq_3, seq_4, wseq_8, varx_d, sigma, mu2, mu_sigma) -eta

    if(!is.null(Cell_covar)){
      beta_out <- Beta_update_cell_covar_cpp(y_i, M_i, ind_cell, seq_2,seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau)
    }else{
      beta_out <- Beta_update_cpp(y_i, m_i, ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau)
    }
    Beta_new <- beta_out$Beta

    delta <- sqrt(sum((Beta_new - Beta)^2) / sum(Beta^2))
    if (is.na(delta)) {
      print(eta); print(tau); print(Beta_new)
      break
    }

    Beta <- Beta_new
    j <- j + 1
  }

  if (j == max_iter+1) {
    print(paste("Failed to converge for",colnames(X)[1], "and", colnames(X)[2], "after", max_iter, "iterations."))
  }

  sigma <- m_i %*% Beta
  e_i <- y_i - M_i %*% Beta
  V_beta <- compute_V_beta_cpp(e_i, M_i,ind_cell, seq_2, seq_3, seq_4, sigma, mu2, mu_sigma, eta, tau,  beta_out$MVM)

  data.frame(
    Beta0 = Beta[1],
    Beta1 = Beta[2],
    Var0 = V_beta[1, 1],
    Var1 = V_beta[2, 2],
    Cov = V_beta[1, 2],
    z_stat = Beta[2] / sqrt(V_beta[2, 2]),
    conv = j <= max_iter
  )
}
