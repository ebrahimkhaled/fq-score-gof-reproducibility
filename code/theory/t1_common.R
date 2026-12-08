# t1_common.R -- the analytic local-power map (34_LOCAL_POWER_MAP.md). Sourced, never run on its own.
#
# Gaussian local limit. For one design X and one true success probability p_true:
#   * the null point is the pseudo-true fit beta* (glm on the fractional response p_true, same X), w = p*(1 - p*);
#   * Q is an orthonormal basis of the range of (I - H), H = W^1/2 X1 (X1'W X1)^-1 X1' W^1/2;
#   * whitened coordinates: a feature column f maps to Q' W^1/2 f, a kernel K to Q' W^1/2 K W^1/2 Q;
#   * every residual score Phi'r equals G' xi with G = Q' W^1/2 Phi and xi = Q' W^-1/2 (y - p*).
# Under the null xi ~ N(0, I). Two versions of the alternative:
#   LOC (primary, the local limit): xi ~ N(delta, I),  delta = Q' W^1/2 d,  d = logit(p_true) - X1 beta*;
#   FA  (fixed alternative, first order): xi ~ N(delta_m, C),  delta_m = Q' W^-1/2 (p_true - p*),
#        C = Q' diag(p_true (1 - p_true) / w) Q.
# Closed-form tests (ORACLE, Rao blocks, quadratic forms) get both; Monte Carlo tests get LOC only.
HERE <- normalizePath(".")   # run every script from the archive root
PAP  <- HERE   # earlier project folder; its two shared files are now in code/common
TH   <- file.path(HERE, "results", "theory")
source(file.path(HERE, "code", "common", "p3_common.R"))   # LAMBDA_GRID, lse, lowrank, bank_family_kernel
source(file.path(HERE, "code", "common", "s3_common.R"))   # draw_dep, eval_one, eval_bank
suppressMessages({ library(ebrahim.gof); library(CompQuadForm); library(splines) })
ALPHA <- 0.05
Z95   <- stats::qnorm(1 - ALPHA)

rng_default <- function() RNGkind("Mersenne-Twister", "Inversion", "Rejection")
seed_at <- function(s) { rng_default(); set.seed(s) }

## ---------------- null point and whitening ----------------
null_point <- function(X1, p_true) {
  f <- suppressWarnings(stats::glm.fit(X1, p_true, family = stats::binomial(),
                                       control = list(epsilon = 1e-13, maxit = 200)))
  list(beta = f$coefficients, p = f$fitted.values, eta = drop(X1 %*% f$coefficients))
}
white_basis <- function(X1, w) {
  sw <- sqrt(w); qw <- qr(X1 * sw)
  list(Q = qr.Q(qw, complete = TRUE)[, -seq_len(qw$rank), drop = FALSE], sw = sw)
}
wfeat <- function(B, Phi) crossprod(B$Q, as.matrix(Phi) * B$sw)
wkern <- function(B, K) { M <- crossprod(B$Q, (K * tcrossprod(B$sw)) %*% B$Q); (M + t(M)) / 2 }

## ---------------- features that depend on X only ----------------
nonbin <- function(X) which(apply(X, 2, function(v) length(unique(v)) > 2))
fq_feats <- function(X) {                                   # P2 / P3 definition
  p <- ncol(X); nb <- nonbin(X)
  F <- cbind(if (length(nb)) X[, nb, drop = FALSE]^2 else NULL,
             if (p >= 2) do.call(cbind, lapply(seq_len(ncol(utils::combn(p, 2))), function(q) {
               pr <- utils::combn(p, 2)[, q]; X[, pr[1]] * X[, pr[2]] })) else NULL)
  scale(F)
}
st_feats <- function(eta) cbind(0.5 * eta^2 * (eta >= 0), -0.5 * eta^2 * (eta < 0))
as_feats <- function(X) {                                   # additive smooth: ns(x_j, df = 4) per non-binary covariate
  nb <- nonbin(X); do.call(cbind, lapply(nb, function(j) splines::ns(X[, j], df = 4)))
}
lc_kernel <- function(X) {                                  # le Cessie kernel, as lc_fast()
  N <- nrow(X); dm <- matrix(0, N, N)
  dl <- lapply(seq_len(ncol(X)), function(j) as.numeric(0.5 * (stats::dist(scale(X[, j])))^2))
  dm[lower.tri(dm)] <- sqrt(rowSums(as.data.frame(dl))); dm <- dm + t(dm)
  pmax(1 - dm / mean(dm), 0)
}
bank_lowranks <- function(X, bank) {                        # P3: atoms on every pair (p = 1: the pair (x1, x1))
  n <- nrow(X); p <- ncol(X); FAM <- c("F1", "F2", "F3", "F4", "F5")
  Zs <- scale(X); U <- apply(X, 2, function(v) (rank(v) - 0.5) / n)
  PRS <- if (p == 1L) matrix(c(1L, 1L), 2, 1) else utils::combn(p, 2)
  sizes <- c(length(bank$F1), vapply(FAM[-1], function(f) nrow(bank[[f]]), 0L))
  idx <- split(seq_len(sum(sizes)), rep(1:5, sizes)); atoms <- lapply(1:5, function(k) list())
  for (q in seq_len(ncol(PRS))) {
    Fall <- eval_bank(bank, Zs[, PRS[1, q]], Zs[, PRS[2, q]], U[, PRS[1, q]], U[, PRS[2, q]])
    for (k in 1:5) atoms[[k]][[q]] <- Fall[, idx[[k]], drop = FALSE]
  }
  lapply(atoms, function(a) { K <- bank_family_kernel(a); if (is.null(K)) list(Phi = matrix(0, n, 0), m = 0L) else lowrank(K) })
}
x_objects <- function(X, bank, with_lc = TRUE, with_projs = TRUE) {
  A <- ebrahim.gof:::.proj_weight(X)
  As <- if (!with_projs) NULL else if (ncol(X) == 1L) A else
    ebrahim.gof:::.proj_weight(base::scale(X[, apply(X, 2, stats::sd) > 0, drop = FALSE]))
  list(Fq = fq_feats(X), AS = as_feats(X), A = A, As = As, Rlc = if (with_lc) lc_kernel(X) else NULL,
       lrP = lowrank(A), lrF = bank_lowranks(X, bank))
}

## ---------------- closed-form powers ----------------
rowlse <- function(L) {
  L <- as.matrix(L)
  if (ncol(L) > 50) m <- L[cbind(seq_len(nrow(L)), max.col(L, ties.method = "first"))] else { m <- L[, 1]; for (j in seq_len(ncol(L))[-1]) m <- pmax(m, L[, j]) }
  m[!is.finite(m)] <- 0; m + log(rowSums(exp(L - m)))
}
pow_chisq <- function(df, ncp) if (df == 0) ALPHA else stats::pchisq(stats::qchisq(1 - ALPHA, df), df, ncp, lower.tail = FALSE)
## P(sum lam_j (Z_j + sqrt(nc_j))^2 > q): Davies (1980); Imhof (1961) if Davies reports a fault.
## (Imhof alone returned 0.5 for very large noncentralities in a test; Davies did not.)
QF_FAULTS <- 0L
qf_tail <- function(q, lam, nc = rep(0, length(lam))) {
  r <- CompQuadForm::davies(q, lam, delta = nc, acc = 1e-7, lim = 200000)
  v <- r$Qq
  if (r$ifault != 0 || !is.finite(v)) { QF_FAULTS <<- QF_FAULTS + 1L
    v <- CompQuadForm::imhof(q, lam, delta = nc, epsabs = 1e-8, epsrel = 1e-8, limit = 50000)$Qq }
  min(max(v, 0), 1)
}
qf_crit <- function(lam) {
  m <- sum(lam); s <- sqrt(2 * sum(lam^2)); f <- function(q) qf_tail(q, lam) - ALPHA
  hi <- m + 6 * s; while (f(hi) > 0) hi <- hi + 4 * s
  stats::uniroot(f, c(m - 2 * s, hi), tol = 1e-10 * s)$root
}
eig_keep <- function(M, rel = 1e-10) {
  e <- eigen((M + t(M)) / 2, symmetric = TRUE); k <- e$values > rel * max(e$values, 0) & e$values > 0
  list(v = e$values[k], E = e$vectors[, k, drop = FALSE])
}
## signed version for kernels that need not be positive definite (the le Cessie kernel (1 - d/h)_+ in p >= 2)
eig_keep_signed <- function(M, rel = 1e-10) {
  e <- eigen((M + t(M)) / 2, symmetric = TRUE); k <- abs(e$values) > rel * max(abs(e$values))
  list(v = e$values[k], E = e$vectors[, k, drop = FALSE])
}
## Rao block: orthonormal basis of the whitened span (the 1e-8 rule of rao() in p2_run.R)
rao_block <- function(G) {
  V <- crossprod(G); e <- eigen((V + t(V)) / 2, symmetric = TRUE)
  k <- e$values > 1e-8 * max(e$values, 0) & e$values > 0
  list(df = sum(k), U = G %*% e$vectors[, k, drop = FALSE] %*% diag(1 / sqrt(e$values[k]), sum(k)),
       E = e$vectors[, k, drop = FALSE], v = e$values[k])
}
## FA power of a quadratic form xi' M xi with xi ~ N(mu, C), given Csq = C^1/2 and Cisq = C^-1/2, critical value q
fa_qf_power <- function(M, mu, Csq, Cisq, q) {
  e <- eig_keep_signed(Csq %*% M %*% Csq); nu <- drop(crossprod(e$E, Cisq %*% mu))
  qf_tail(q, e$v, nu^2)
}
## decomposition of a departure delta in the eigen-directions of a weighting (eigenvalues lam, orthonormal U)
decomp <- function(lam, U, delta) {
  d2 <- sum(delta^2); dj <- drop(crossprod(U, delta))^2
  c(df_eff = sum(lam)^2 / sum(lam^2), kappa = sum(lam * dj) / (d2 * sum(lam^2) / sum(lam)),
    top1 = dj[1] / d2, top3 = sum(dj[seq_len(min(3, length(dj)))]) / d2)
}

## ---------------- Monte Carlo pieces (rows = draws) ----------------
lbf_kernel_rows <- function(S, G) {                         # Lambda = I component, V = G'G
  e <- eig_keep(crossprod(G), 1e-8); if (!length(e$v)) return(rep(0, nrow(S)))
  U2 <- (S %*% e$E)^2; v <- e$v
  L <- vapply(LAMBDA_GRID / sum(v), function(s2) sum(-0.5 * log1p(s2 * v)) + drop(U2 %*% (0.5 * s2 / (1 + s2 * v))), numeric(nrow(S)))
  rowlse(matrix(L, nrow(S))) - log(length(LAMBDA_GRID))
}
rao_rows <- function(S, G) {
  e <- eig_keep(crossprod(G), 1e-8); if (!length(e$v)) return(list(R = rep(0, nrow(S)), k = 0L))
  list(R = drop((S %*% e$E)^2 %*% (1 / e$v)), k = length(e$v))
}
lbf_gprior_rows <- function(R, k) {
  if (k == 0) return(rep(0, length(R)))
  L <- vapply(LAMBDA_GRID / k, function(s2) -k / 2 * log1p(s2) + 0.5 * (s2 / (1 + s2)) * R, numeric(length(R)))
  rowlse(matrix(L, length(R))) - log(length(LAMBDA_GRID))
}
crit_mc <- function(t0) stats::quantile(t0, 1 - ALPHA, names = FALSE, type = 7)
addcol <- function(M, v) M + rep(v, each = nrow(M))           # add v[j] to column j
pow_mc  <- function(t0, t1) mean(t1 > crit_mc(t0))

## the four-block weight grid of the minimax question (ST, FQ, P, AS), step 0.1
WGRID <- local({ g <- expand.grid(a = 0:10, b = 0:10, c = 0:10); g <- g[rowSums(g) <= 10, ]
  W <- cbind(g$a, g$b, g$c, 10 - rowSums(g)) / 10; colnames(W) <- c("ST", "FQ", "P", "AS"); W })
grid_stats <- function(LB4) {                               # LB4: N x 4 log BFs -> N x nrow(WGRID) statistics log sum_b w_b BF_b
  m <- LB4[, 1]; for (j in 2:ncol(LB4)) m <- pmax(m, LB4[, j])
  m + log(exp(pmax(LB4 - m, -700)) %*% t(WGRID))
}

## ---------------- one cell ----------------
## X, X1: design; p_true: truth; xo: x_objects(X); Xi: N x (n - k) standard normal draws;
## room: list of named n x K matrices of departure functions on the logit scale (mixture atoms; mean over atoms)
## extra: optional function(B, delta, Xi) returning more named numbers (D2 atom tests)
eval_cell <- function(X, X1, p_true, xo, Xi, room = list(), extra = NULL, want_grid = TRUE) {
  np <- null_point(X1, p_true); w <- np$p * (1 - np$p); B <- white_basis(X1, w); nk <- ncol(B$Q)
  d <- stats::qlogis(p_true) - np$eta
  delta <- drop(wfeat(B, d)); d2 <- sum(delta^2)
  mu <- drop(crossprod(B$Q, (p_true - np$p) / B$sw))
  C <- crossprod(B$Q * (p_true * (1 - p_true) / w), B$Q); eC <- eigen((C + t(C)) / 2, symmetric = TRUE)
  Csq <- eC$vectors %*% (sqrt(pmax(eC$values, 0)) * t(eC$vectors)); Cisq <- eC$vectors %*% (t(eC$vectors) / sqrt(pmax(eC$values, 1e-12)))
  out <- c(ncp_oracle = d2, ncp_fa = sum(mu^2))
  ## ORACLE: two-sided 1 df along the true direction; ORACLE1S: one-sided (= the Bayes test when only the size is unknown)
  a <- delta / sqrt(d2); m1 <- sum(a * mu); s1 <- sqrt(drop(crossprod(a, C %*% a)))
  out["ORACLE"] <- pow_chisq(1, d2); out["ORACLE1S"] <- stats::pnorm(sqrt(d2) - Z95)
  out["FA_ORACLE"] <- stats::pnorm((-stats::qnorm(1 - ALPHA / 2) - m1) / s1) + stats::pnorm((m1 - stats::qnorm(1 - ALPHA / 2)) / s1)
  ## Rao blocks
  G <- list(ST = wfeat(B, st_feats(np$eta)), FQ = wfeat(B, xo$Fq), AS = wfeat(B, xo$AS))
  G$FQS <- cbind(G$ST, G$FQ)
  for (b in c("ST", "FQ", "FQS", "AS")) {
    rb <- rao_block(G[[b]]); ncp <- sum(crossprod(rb$U, delta)^2)
    out[b] <- pow_chisq(rb$df, ncp); out[paste0("df_", b)] <- rb$df; out[paste0("kap_", b)] <- ncp / d2
    BB <- crossprod(rb$U, C %*% rb$U); eb <- eig_keep(BB); nu <- drop(crossprod(eb$E, crossprod(rb$U, mu))) / sqrt(eb$v)
    out[paste0("FA_", b)] <- qf_tail(stats::qchisq(1 - ALPHA, rb$df), eb$v, nu^2)
  }
  ## quadratic forms with full kernels (PROJS = PROJ when p = 1)
  for (b in c("PROJ", "PROJS", "LC")) {
    K <- switch(b, PROJ = xo$A, PROJS = xo$As, LC = xo$Rlc); if (is.null(K)) next
    nm4 <- paste0(c("dfe_", "kap_", "top1_", "top3_"), b)
    if (b == "PROJS" && ncol(X) == 1L) { out[c(b, paste0("FA_", b), nm4)] <- out[c("PROJ", "FA_PROJ", paste0(c("dfe_", "kap_", "top1_", "top3_"), "PROJ"))]; next }
    M <- wkern(B, K); e <- eig_keep_signed(M); q <- qf_crit(e$v)
    out[b] <- qf_tail(q, e$v, drop(crossprod(e$E, delta))^2)
    out[paste0("FA_", b)] <- fa_qf_power(M, mu, Csq, Cisq, q)
    out[nm4] <- decomp(e$v, e$E, delta)
  }
  ## low-rank kernel components (P, F1-F5): decomposition of their quadratic-form proxy G G'
  G$P <- wfeat(B, xo$lrP$Phi); for (k in 1:5) G[[paste0("F", k)]] <- wfeat(B, xo$lrF[[k]]$Phi)
  for (b in c("P", paste0("F", 1:5))) if (ncol(G[[b]])) {
    e <- eig_keep(crossprod(G[[b]]), 1e-8); U <- G[[b]] %*% e$E %*% diag(1 / sqrt(e$v), length(e$v))
    out[paste0(c("dfe_", "kap_", "top1_", "top3_"), b)] <- decomp(e$v, U, delta)
  }
  Gb <- do.call(cbind, lapply(paste0("F", 1:5), function(b) G[[b]])) / sqrt(5)   # GP-bank proxy kernel: mean of the five
  if (ncol(Gb)) { e <- eig_keep(crossprod(Gb), 1e-8); U <- Gb %*% e$E %*% diag(1 / sqrt(e$v), length(e$v))
    out[paste0(c("dfe_", "kap_", "top1_", "top3_"), "GPB")] <- decomp(e$v, U, delta) }
  ## Monte Carlo of the Gaussian limit: null scores S0 = Xi G; LOC alternative S0 + delta'G;
  ## FA alternative Xi C^1/2 G + mu'G (same normals, so the three are paired)
  nms <- c("ST", "FQ", "AS", "P", paste0("F", 1:5)); Gall <- do.call(cbind, G[nms])
  col <- split(seq_len(ncol(Gall)), rep(nms, vapply(G[nms], ncol, 0L)))[nms]
  S0 <- Xi %*% Gall; S1 <- addcol(S0, drop(crossprod(Gall, delta)))
  S2 <- addcol(Xi %*% (Csq %*% Gall), drop(crossprod(Gall, mu)))
  comp <- function(S) {
    rs <- rao_rows(S[, col$ST, drop = FALSE], G$ST); rq <- rao_rows(S[, col$FQ, drop = FALSE], G$FQ)
    rqs <- rao_rows(S[, c(col$ST, col$FQ), drop = FALSE], G$FQS); ra <- rao_rows(S[, col$AS, drop = FALSE], G$AS)
    L <- cbind(I = lbf_gprior_rows(rs$R, rs$k), Q = lbf_gprior_rows(rq$R, rq$k),
               P = lbf_kernel_rows(S[, col$P, drop = FALSE], G$P),
               sapply(paste0("F", 1:5), function(b) if (length(col[[b]])) lbf_kernel_rows(S[, col[[b]], drop = FALSE], G[[b]]) else rep(0, nrow(S))),
               AS = lbf_gprior_rows(ra$R, ra$k), FQS = lbf_gprior_rows(rqs$R, rqs$k))
    L
  }
  L0 <- comp(S0); L1 <- comp(S1); L2 <- comp(S2)
  stat <- function(L) cbind(
    HB = rowlse(L[, c("I", "Q", "FQS")]) - log(3),
    MKH = rowlse(addcol(L[, c("I", "Q", "P", paste0("F", 1:5))], log(c(rep(1 / 6, 3), rep(1 / 10, 5))))),
    MKEQ = rowlse(L[, c("I", "Q", "P", paste0("F", 1:5))]) - log(8),
    GPBANK = rowlse(L[, paste0("F", 1:5)]) - log(5),
    L[, c("P", paste0("F", 1:5))])
  T0 <- stat(L0); T1 <- stat(L1); T2 <- stat(L2)
  for (b in colnames(T0)) { out[b] <- pow_mc(T0[, b], T1[, b]); out[paste0("FA_", b)] <- pow_mc(T0[, b], T2[, b]) }
  out["MC_FQ"] <- pow_mc(L0[, "Q"], L1[, "Q"]); out["MC_FA_FQ"] <- pow_mc(L0[, "Q"], L2[, "Q"])   # checks of the closed forms
  ## Bayes tests over declared departure sets ("room")
  for (rn in names(room)) {
    Dl <- wfeat(B, room[[rn]]); half <- colSums(Dl^2) / 2
    Z0 <- Xi %*% Dl; t0 <- rowlse(addcol(Z0, -half))
    z1 <- addcol(Z0, drop(crossprod(Dl, delta)) - half); z2 <- addcol(Xi %*% (Csq %*% Dl), drop(crossprod(Dl, mu)) - half)
    out[rn] <- pow_mc(t0, rowlse(z1)); out[paste0("FA_", rn)] <- pow_mc(t0, rowlse(z2))
  }
  if (!is.null(extra)) out <- c(out, extra(B, delta, Xi, mu, Csq))
  grid <- NULL
  if (want_grid) {
    g0 <- grid_stats(L0[, c("I", "Q", "P", "AS")]); g1 <- grid_stats(L1[, c("I", "Q", "P", "AS")]); g2 <- grid_stats(L2[, c("I", "Q", "P", "AS")])
    cr <- apply(g0, 2, crit_mc)
    grid <- c(colMeans(g1 > rep(cr, each = nrow(g1))), colMeans(g2 > rep(cr, each = nrow(g2))))
  }
  out["qf_faults"] <- QF_FAULTS
  list(out = out, grid = grid)
}

## ---------------- row writing with resume ----------------
append_row <- function(file, vals) {
  if (!file.exists(file)) writeLines(paste(names(vals), collapse = ","), file)
  cat(paste(vals, collapse = ","), "\n", sep = "", file = file, append = TRUE)
}
done_keys <- function(file, keycols) {
  if (!file.exists(file)) return(character(0)); d <- utils::read.csv(file, stringsAsFactors = FALSE)
  if (!nrow(d)) return(character(0)); do.call(paste, c(d[keycols], sep = "_"))
}
fmt <- function(v) { s <- sprintf("%.6g", v); names(s) <- names(v); s }
