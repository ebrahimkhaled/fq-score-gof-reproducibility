# dg21_arms.R -- the DG2.1 arms from one data set's component log Bayes factors (40_DG21_PLAN.md sec. 1 and 5,
# sec. 9 Amendment A). Used identically on the fresh design benchmarks (components from dg21_components.R) and on the
# held-out P4 data sets (components read from P4's stored replicate statistics).
#
# L: (B+1) x 8 matrix, columns I, Q, P, F1..F5, row 1 = the observed fit, rows 2.. = the refits; a failed fit is +Inf
# in every column (P4's convention). RQ: the FQ Rao statistic per fit (same ranks as L[, "Q"]).
#
#   dg21_boot_p(T)                 p = (1 + #{replicate >= observed}) / (B + 1); non-finite or NA counts as +Inf
#   dg21_gate_stat(L, pen)         log(BF_Q + sum_c exp(-pen_c) BF_c), pen named over I, P, F1..F5
#                                  (DG2.1-G with the learned penalties; G-FIX3 with every pen_c = 3; BIC-mix with
#                                  pen_c = (m_c / 2) log n)
#   dg21_wminp_p(M, w)             weighted bootstrap min-p (MINP-NF's construction, p2_run.R lines 179-182, with weights):
#                                  each fit's p-value per column from the OTHER B fits, then min_k p_k / w_k per fit,
#                                  then the observed minimum ranked among the replicates' minima
#   dg21_arms(L, RQ, d_pen, m, n, im, fqdf)  every DG2.1 arm's p-value for one data set, including the reported-only
#                                  reference arms G-FIX3, WMINP-65 (sec. 9) and IM_FULL, IM_DIAG, FQ-chi2 (sec. 9b)

DG21_FAM <- c("F1", "F2", "F3", "F4", "F5")
DG21_OTHERS <- c("I", "P", DG21_FAM)

dg21_boot_p <- function(T) { T[!is.finite(T) | is.na(T)] <- Inf; (1 + sum(T[-1] >= T[1])) / length(T) }

dg21_rowlse <- function(M) {
  m <- apply(M, 1, max)
  out <- m + log(rowSums(exp(M - m)))
  out[is.infinite(m)] <- m[is.infinite(m)]
  out
}

dg21_gate_stat <- function(L, pen) {
  pen <- pen[DG21_OTHERS]; stopifnot(!anyNA(pen))
  dg21_rowlse(cbind(L[, "Q"], sweep(L[, DG21_OTHERS, drop = FALSE], 2, pen, "-")))
}

dg21_wminp_p <- function(M, w) {
  M <- as.matrix(M); M[!is.finite(M) | is.na(M)] <- Inf; B <- nrow(M) - 1L
  pm <- sapply(seq_len(ncol(M)), function(k) { v <- M[, k]; vapply(seq_along(v), function(b) (1 + sum(v[-b] >= v[b])) / B, 0) })
  pm <- matrix(pm, nrow(M))
  mn <- apply(sweep(pm, 2, w, "/"), 1, min)
  (1 + sum(mn[-1] <= mn[1])) / (B + 1)
}

## d_pen: named list of learned penalty vectors (DG2.1-G and each seed), may be empty before training;
## m: component ranks from dg21_fixed() (NULL on the held-out sets, where BIC-mix is not computed); n: sample size
## im: output of dg21_im() (fresh benchmarks and the in-prior check only; NULL on the held-out sets); fqdf: FQ's df at
## the observed fit (for FQ-chi2)
dg21_arms <- function(L, RQ, d_pen = list(), m = NULL, n = NULL, im = NULL, fqdf = NULL) {
  mk <- function(wts, cols) dg21_rowlse(sweep(L[, cols, drop = FALSE], 2, log(wts), "+"))
  p <- c(FQ = dg21_boot_p(RQ),
         Q = dg21_boot_p(L[, "Q"]),
         MKH = dg21_boot_p(mk(c(rep(1 / 6, 3), rep(1 / 10, 5)), c("I", "Q", "P", DG21_FAM))),
         GPBANK = dg21_boot_p(mk(rep(1 / 5, 5), DG21_FAM)),
         GFIX3 = dg21_boot_p(dg21_gate_stat(L, stats::setNames(rep(3, 7), DG21_OTHERS))),
         WMINP65 = dg21_wminp_p(cbind(RQ, L[, DG21_FAM]), c(.65, rep(.07, 5))))
  if (!is.null(m) && !is.null(n)) p["BICMIX"] <- dg21_boot_p(dg21_gate_stat(L, m[DG21_OTHERS] / 2 * log(n)))
  for (nm in names(d_pen)) p[nm] <- dg21_boot_p(dg21_gate_stat(L, d_pen[[nm]]))
  ## Amendment A.2 reference arms (reported only): IM tests with bootstrap and chi-square p-values; FQ with chi-square
  chi <- function(s, df) if (is.finite(s) && isTRUE(df > 0)) stats::pchisq(s, df, lower.tail = FALSE) else NA_real_
  if (!is.null(im)) {
    p["IMFULL"] <- dg21_boot_p(im$TF); p["IMFULL_chi2"] <- chi(im$TF[1], im$df[["full"]])
    p["IMDIAG"] <- dg21_boot_p(im$TD); p["IMDIAG_chi2"] <- chi(im$TD[1], im$df[["diag"]])
  }
  if (!is.null(fqdf)) p["FQ_chi2"] <- chi(RQ[1], fqdf)
  p
}
