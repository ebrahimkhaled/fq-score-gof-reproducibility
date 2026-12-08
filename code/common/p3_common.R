# p3_common.R -- the exact Gaussian-prior Bayes factors of P3 (27_P3_EXACT_KERNEL_MIXTURE_PLAN.md section 1).
# Sourced by p3_tests.R and p3_run.R.
#
# A component is a feature matrix Phi (n x m) with prior covariance Lambda = I (kernel components: Phi Phi' is the
# low-rank kernel) or the g-prior Lambda = V^{-1} (the index block I and the quadratic block Q).
# For one fit: S = Phi' r, V = Phi' Sigma0 Phi with Sigma0 = W - W X1 (X1'W X1)^{-1} X1'W.
#   Lambda = I:  G = V (on its range), so with V = E diag(v) E' and u = E'S,
#                log BF(s2) = sum_i [ -1/2 log(1 + s2 v_i) + 1/2 (s2 v_i / (1 + s2 v_i)) u_i^2 / v_i ],  s2 = lambda / sum(v)
#   g-prior:     G = I_k, so log BF(s2) = -k/2 log(1 + s2) + 1/2 (s2 / (1 + s2)) R,  R = Rao statistic,  s2 = lambda / k
# BF = mean over lambda in {6.25, 12.25, 20.25}; directions with v below 1e-8 x max(v) are dropped.

LAMBDA_GRID <- c(6.25, 12.25, 20.25)

lse <- function(v) { m <- max(v); if (!is.finite(m)) return(m); m + log(sum(exp(v - m))) }

## efficient pieces of one component for one fit
eff_SV <- function(Phi, r, w, X1, Mi) {
  C <- crossprod(X1 * w, Phi)
  list(S = drop(crossprod(Phi, r)), V = crossprod(Phi * w, Phi) - crossprod(C, Mi %*% C))
}

## log BF of a Lambda = I component at one s2 (or the lambda-grid average when s2 = NULL)
logbf_kernel <- function(S, V, s2 = NULL) {
  e <- eigen((V + t(V)) / 2, symmetric = TRUE); keep <- e$values > 1e-8 * max(e$values, 0) & e$values > 0
  if (!any(keep)) return(0)
  v <- e$values[keep]; u <- drop(crossprod(e$vectors[, keep, drop = FALSE], S))
  one <- function(s2) sum(-0.5 * log1p(s2 * v) + 0.5 * (s2 * v / (1 + s2 * v)) * u^2 / v)
  if (!is.null(s2)) return(one(s2))
  lse(vapply(LAMBDA_GRID / sum(v), one, 0)) - log(length(LAMBDA_GRID))
}

## Rao statistic and df of a block (g-prior components)
rao_of <- function(S, V) {
  e <- eigen((V + t(V)) / 2, symmetric = TRUE); keep <- e$values > 1e-8 * max(e$values, 0) & e$values > 0
  if (!any(keep)) return(c(R = 0, df = 0))
  u <- drop(crossprod(e$vectors[, keep, drop = FALSE], S)); c(R = sum(u^2 / e$values[keep]), df = sum(keep))
}
logbf_gprior <- function(R, k, s2 = NULL) {
  if (k == 0) return(0)
  one <- function(s2) -k / 2 * log1p(s2) + 0.5 * (s2 / (1 + s2)) * R
  if (!is.null(s2)) return(one(s2))
  lse(vapply(LAMBDA_GRID / k, one, 0)) - log(length(LAMBDA_GRID))
}

## low-rank factor of a PSD kernel: top eigenpairs reaching 99% of the (positive) trace, at most 60
lowrank <- function(K, frac = 0.99, cap = 60L) {
  e <- eigen((K + t(K)) / 2, symmetric = TRUE); v <- pmax(e$values, 0); tr <- sum(v)
  if (tr <= 0) return(list(Phi = matrix(0, nrow(K), 0), captured = 0, m = 0L))
  m <- min(cap, which(cumsum(v) / tr >= frac)[1])
  list(Phi = e$vectors[, seq_len(m), drop = FALSE] %*% diag(sqrt(v[seq_len(m)]), m), captured = sum(v[seq_len(m)]) / tr, m = m)
}

## bank kernel of one family: atoms on every listed covariate pair, each atom centred and scaled to sd 1
## (degenerate atoms, sd ~ 0, dropped), K = F F' / #atoms
bank_family_kernel <- function(atoms_by_pair) {
  F <- do.call(cbind, atoms_by_pair)
  sdv <- apply(F, 2, stats::sd); F <- F[, sdv > 1e-8, drop = FALSE]
  if (!ncol(F)) return(NULL)
  F <- scale(F); tcrossprod(F) / ncol(F)
}
