# dg21_components.R -- the eight exact component log Bayes factors of DG2.1 (40_DG21_PLAN.md sec. 1a) for one data set
# and all its fits, plus the X-only quantities the arms need. The component code is p4_run.R's (= p3_run.R's), so the
# statistics equal what P3 and P4 computed and stored.
#
#   dg21_fixed(Xb, Xm)                      X-only pieces: FQ features, projection and bank low-rank factors, ranks
#   dg21_components(fx, Xm, YY, PP, BETA)   (B+1) x 8 matrix of log BFs, columns I, Q, P, F1..F5 (row 1 = observed
#                                           fit), the FQ Rao statistic per fit, and the FQ df; failed fits are +Inf
#   dg21_gate_input(Xm)                     the gate's design summary d (X only; plan sec. 2)
#
# Needs, already sourced/loaded by the caller: p3_common.R, s3_common.R, library(ebrahim.gof),
# BANK = readRDS(results/s3/bank.rds), SUB = readRDS(results/p3/d10_atom_subsample.rds).

DG21_FAM <- c("F1", "F2", "F3", "F4", "F5")
DG21_COMP <- c("I", "Q", "P", DG21_FAM)

dg21_fixed <- function(Xb, Xm, keepA = FALSE) {
  Xb <- as.matrix(Xb); Xm <- as.matrix(Xm); n <- nrow(Xb); pb <- ncol(Xb)
  nb <- which(apply(Xb, 2, function(v) length(unique(v)) > 2))
  Fq <- cbind(if (length(nb)) Xb[, nb, drop = FALSE]^2 else NULL,
              if (pb >= 2) { PRq <- utils::combn(pb, 2); do.call(cbind, lapply(seq_len(ncol(PRq)), function(q) Xb[, PRq[1, q]] * Xb[, PRq[2, q]])) } else NULL)
  Fq <- scale(Fq); Fq <- Fq[, colSums(is.finite(Fq)) == n, drop = FALSE]
  A <- ebrahim.gof:::.proj_weight(Xm)
  lrP <- lowrank(A)
  Zs <- scale(Xb); U <- apply(Xb, 2, function(v) (rank(v) - 0.5) / n); U <- matrix(U, n, pb)
  PRS <- if (pb == 1L) matrix(c(1L, 1L), 2, 1) else utils::combn(pb, 2)
  bank <- BANK
  if (ncol(PRS) > 3L) { bank$F1 <- bank$F1[SUB[[1]]]; for (k in 2:5) bank[[DG21_FAM[k]]] <- bank[[DG21_FAM[k]]][SUB[[k]], ] }
  sizes <- c(length(bank$F1), vapply(DG21_FAM[-1], function(f) nrow(bank[[f]]), 0L)); idx <- split(seq_len(sum(sizes)), rep(1:5, sizes))
  atoms <- lapply(1:5, function(k) list())
  for (q in seq_len(ncol(PRS))) {
    Fall <- eval_bank(bank, Zs[, PRS[1, q]], Zs[, PRS[2, q]], U[, PRS[1, q]], U[, PRS[2, q]])
    for (k in 1:5) atoms[[k]][[q]] <- Fall[, idx[[k]], drop = FALSE]
  }
  lrF <- lapply(atoms, function(a) { K <- bank_family_kernel(a); if (is.null(K)) list(Phi = matrix(0, n, 0), m = 0L) else lowrank(K) })
  list(Fq = Fq, lrP = lrP, lrF = lrF, A = if (keepA) A else NULL,
       m = c(I = 2L, Q = ncol(Fq), P = lrP$m, stats::setNames(vapply(lrF, function(z) as.integer(z$m), 0L), DG21_FAM)))
}

## YY, PP: n x (B+1) outcomes and fitted probabilities; BETA: (p+1) x (B+1); a failed fit has NA in PP[1, b]
dg21_components <- function(fx, Xm, YY, PP, BETA) {
  X1 <- cbind(1, as.matrix(Xm)); B1 <- ncol(PP)
  L <- matrix(Inf, B1, 8, dimnames = list(NULL, DG21_COMP)); RQ <- rep(Inf, B1); fqdf <- NA
  for (b in seq_len(B1)) {
    if (is.na(PP[1, b]) || !all(is.finite(BETA[, b]))) next
    w <- PP[, b] * (1 - PP[, b])
    Mi <- tryCatch(solve(crossprod(X1 * w, X1)), error = function(e) NULL); if (is.null(Mi)) next
    r <- YY[, b] - PP[, b]; eta <- drop(X1 %*% BETA[, b])
    Zst <- cbind(0.5 * eta^2 * (eta >= 0), -0.5 * eta^2 * (eta < 0))
    sv <- eff_SV(fx$Fq, r, w, X1, Mi); fq <- rao_of(sv$S, sv$V)
    sv <- eff_SV(Zst, r, w, X1, Mi); st <- rao_of(sv$S, sv$V)
    if (b == 1L) fqdf <- fq[["df"]]
    RQ[b] <- fq[["R"]]
    L[b, "I"] <- logbf_gprior(st[["R"]], st[["df"]]); L[b, "Q"] <- logbf_gprior(fq[["R"]], fq[["df"]])
    sv <- eff_SV(fx$lrP$Phi, r, w, X1, Mi); L[b, "P"] <- logbf_kernel(sv$S, sv$V)
    for (k in 1:5) L[b, DG21_FAM[k]] <- if (fx$lrF[[k]]$m > 0) { sv <- eff_SV(fx$lrF[[k]]$Phi, r, w, X1, Mi); logbf_kernel(sv$S, sv$V) } else 0
  }
  L[!is.finite(L)] <- Inf
  list(L = L, RQ = RQ, fqdf = fqdf)
}

## Information-matrix reference arms (40 sec. 9b, Amendment A.2; 43_FQ_PRECEDENTS.md sec. 3), per fit:
##   IM_FULL  efficient-information score statistic on the directions (1 - 2 p_hat) z, z = every monomial of degree <= 2 in
##            (1, x): 1, x_j, x_j x_k (j <= k); a binary square equals its covariate and is left out. The covariates are
##            standardised first, which leaves the span unchanged (all lower-degree terms are in it).
##   IM_DIAG  the same with z = (1, x_1^2, ..., x_p^2) on the raw covariates (SAS "Information Matrix Diagonal",
##            ebrahim.gof's gof_im); each column is centred and scaled first, which leaves the span unchanged because
##            (1 - 2 p_hat) * 1 is in it.
## Returns per-fit statistics (failed fits +Inf) and the kept df at the observed fit.
dg21_im <- function(Xm, YY, PP, BETA) {
  X <- as.matrix(Xm); n <- nrow(X); p <- ncol(X); X1 <- cbind(1, X); B1 <- ncol(PP)
  bin <- apply(X, 2, function(v) length(unique(v)) <= 2)
  Zs <- scale(X)
  mono <- list(Zs)
  for (j in seq_len(p)) for (k in j:p) if (!(j == k && bin[j])) mono[[length(mono) + 1]] <- Zs[, j] * Zs[, k]
  Mfull <- cbind(1, do.call(cbind, mono))
  Q2 <- X^2; Q2 <- sweep(sweep(Q2, 2, colMeans(Q2)), 2, pmax(apply(Q2, 2, stats::sd), 1e-12), "/")
  Mdiag <- cbind(1, Q2)
  TF <- TD <- rep(Inf, B1); df <- c(full = NA, diag = NA)
  for (b in seq_len(B1)) {
    if (is.na(PP[1, b]) || !all(is.finite(BETA[, b]))) next
    ph <- PP[, b]; w <- ph * (1 - ph)
    Mi <- tryCatch(solve(crossprod(X1 * w, X1)), error = function(e) NULL); if (is.null(Mi)) next
    r <- YY[, b] - ph; g <- 1 - 2 * ph
    sv <- eff_SV(Mfull * g, r, w, X1, Mi); rf <- rao_of(sv$S, sv$V)
    sv <- eff_SV(Mdiag * g, r, w, X1, Mi); rd <- rao_of(sv$S, sv$V)
    TF[b] <- rf[["R"]]; TD[b] <- rd[["R"]]
    if (b == 1L) df <- c(full = rf[["df"]], diag = rd[["df"]])
  }
  list(TF = TF, TD = TD, df = df)
}

## the gate's design summary d (plan sec. 2): X only, so every refit sees exactly the observed value
dg21_gate_input <- function(Xm) {
  X <- as.matrix(Xm); n <- nrow(X); p <- ncol(X)
  bin <- apply(X, 2, function(v) length(unique(v)) <= 2)
  Z <- scale(X)
  cont <- which(!bin & apply(X, 2, stats::sd) > 0)
  sk <- if (length(cont)) abs(colMeans(Z[, cont, drop = FALSE]^3)) else 0
  lk <- if (length(cont)) log(colMeans(Z[, cont, drop = FALSE]^4)) else 0
  cr <- if (p >= 2) { C <- suppressWarnings(stats::cor(X)); C[!is.finite(C)] <- 0; mean(abs(C[upper.tri(C)])) } else 0
  pc <- min(p, 10)                                       # clipped as in plan sec. 2 (plasmode has p = 17 and 20)
  c(log_n = log(n), p10 = pc / 10, bin_share = mean(bin), log_pairs = log1p(pc * (pc - 1) / 2),
    skew_mean = mean(sk), skew_max = max(sk), lkurt_mean = mean(lk), lkurt_max = max(lk), corr_mean = cr)
}
