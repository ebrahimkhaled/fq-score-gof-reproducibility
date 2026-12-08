# dg2_features.R -- DeepGOF-2 inputs, the closed-form bar MK-same, and the network forward pass, in base R.
# The R twin of dg2_features.py (32_DEEPGOF2_NETWORK_PLAN.md sections 2-5); dg2_check.R proves they agree.
#
#   dg2_prep(X)                    everything that depends on X only (fixed across refits)
#   dg2_fit(pre, y, ph, beta)      the tokens of one fit; beta on the raw scale, intercept first
#   dg2_mk_same(f, pre)            T_MKsame
#   dg2_load_net(dir)              weights exported by dg2_train.py
#   dg2_forward(net, FF)           network output for a list of fits (one batch)

DG2_LAM <- c(6.25, 12.25, 20.25)
DG2_THR <- (1:9) / 10
DG2_W <- c(shape = 0.60, prod = 0.25, link = 0.15)
DG2_PI <- c(quad = 0.35, smooth = 0.50, thr = 0.15)
DG2_TOL_G <- 1e-12
DG2_TOL_D <- 1e-4

dg2_lse <- function(v) { m <- max(v); if (!is.finite(m)) return(m); m + log(sum(exp(v - m))) }

dg2_quant7 <- function(v, probs) {
  x <- sort(v); n <- length(x); idx <- 1 + (n - 1) * probs
  lo <- floor(idx); hi <- ceiling(idx); qs <- x[lo]; h <- idx - lo
  sel <- (idx > lo) & (x[hi] != qs)
  qs[sel] <- (1 - h[sel]) * qs[sel] + h[sel] * x[hi[sel]]
  qs
}

dg2_cs <- function(F) {
  F <- as.matrix(F)
  nonconst <- apply(F, 2, max) > apply(F, 2, min)
  F <- sweep(F, 2, colMeans(F))
  sd <- sqrt(colSums(F^2) / (nrow(F) - 1))
  out <- matrix(0, nrow(F), ncol(F)); ok <- nonconst & sd > 0
  if (any(ok)) out[, ok] <- sweep(F[, ok, drop = FALSE], 2, sd[ok], "/")
  out
}

dg2_prep <- function(X) {
  X <- as.matrix(X); storage.mode(X) <- "double"; dimnames(X) <- NULL
  n <- nrow(X); p <- ncol(X)
  mx <- colMeans(X); Xc <- sweep(X, 2, mx); sdx <- sqrt(colSums(Xc^2) / (n - 1))
  Z <- sweep(Xc, 2, sdx, "/")
  binary <- apply(X, 2, function(v) length(unique(v)) <= 2)
  U <- apply(X, 2, function(v) (rank(v, ties.method = "average") - 0.5) / n)
  U <- matrix(U, n, p)
  cont <- which(!binary)
  blocks <- lapply(cont, function(j) {
    z <- Z[, j]; k <- dg2_quant7(z, c(0.25, 0.5, 0.75))
    dg2_cs(cbind(z^2, z^3, pmax(z - k[1], 0)^3, pmax(z - k[2], 0)^3, pmax(z - k[3], 0)^3))
  })
  thr <- lapply(cont, function(j) dg2_cs(outer(U[, j], DG2_THR, ">") * 1))
  pairs <- if (p >= 2) t(utils::combn(p, 2)) else matrix(0L, 0, 2)
  prod <- if (nrow(pairs)) dg2_cs(sapply(seq_len(nrow(pairs)), function(q) Z[, pairs[q, 1]] * Z[, pairs[q, 2]])) else matrix(0, n, 0)
  if (nrow(pairs) && !is.matrix(prod)) prod <- matrix(prod, n)
  corr <- if (nrow(pairs)) vapply(seq_len(nrow(pairs)), function(q) min(max(sum(Z[, pairs[q, 1]] * Z[, pairs[q, 2]]) / (n - 1), -1), 1), 0) else numeric(0)
  pflags <- if (nrow(pairs)) cbind(as.numeric(binary[pairs[, 1]] != binary[pairs[, 2]]), as.numeric(binary[pairs[, 1]] & binary[pairs[, 2]])) else matrix(0, 0, 2)
  F1 <- do.call(cbind, c(blocks, thr, list(prod)))
  list(n = n, p = p, X = X, mx = mx, sdx = sdx, Z = Z, U = U, binary = binary, cont = cont, pairs = pairs,
       F1 = F1, nsm = 5L * length(cont), nth = 9L * length(cont), npr = nrow(pairs),
       skew = pmin(pmax(colMeans(Z^3), -6), 6) / 3, lkurt = log(colMeans(Z^4)), corr = corr, pflags = pflags,
       X1s = cbind(1, Z))
}

## ordered Gram-Schmidt in the efficient metric (pivot-free Cholesky with drops), as gs_white() in Python
dg2_gs <- function(S, V, G, sw) {
  m <- length(S); L <- matrix(0, m, m); z <- numeric(m); keep <- logical(m)
  for (k in seq_len(m)) {
    if (G[k] <= DG2_TOL_G * sw) next
    kl <- which(keep[seq_len(k - 1)])
    for (l in kl) {
      ql <- kl[kl < l]
      L[k, l] <- (V[k, l] - sum(L[k, ql] * L[l, ql])) / L[l, l]
    }
    d <- V[k, k] - sum(L[k, kl] * L[k, kl])
    if (d <= DG2_TOL_D * G[k]) { L[k, kl] <- 0; next }
    L[k, k] <- sqrt(d); keep[k] <- TRUE
    z[k] <- (S[k] - sum(L[k, kl] * z[kl])) / L[k, k]
  }
  list(z = z, keep = keep)
}

dg2_fit <- function(pre, y, ph, beta) {
  n <- pre$n; p <- pre$p
  r <- y - ph; w <- ph * (1 - ph); sw <- sum(w)
  X1s <- pre$X1s
  Mi <- solve(crossprod(X1s * w, X1s))
  eta <- beta[1] + drop(pre$X %*% beta[-1])
  Fst <- dg2_cs(cbind(0.5 * eta^2 * (eta >= 0), -0.5 * eta^2 * (eta < 0)))
  F <- cbind(pre$F1, Fst); WF <- F * w
  S <- drop(crossprod(F, r)); G <- colSums(F * WF)
  C <- crossprod(X1s, WF); MiC <- Mi %*% C
  Vd <- G - colSums(C * MiC)
  block <- function(ix) dg2_gs(S[ix], crossprod(F[, ix, drop = FALSE], WF[, ix, drop = FALSE]) - crossprod(C[, ix, drop = FALSE], MiC[, ix, drop = FALSE]), G[ix], sw)
  single <- function(ix) {
    keep <- !(G[ix] <= DG2_TOL_G * sw | Vd[ix] <= DG2_TOL_D * G[ix])
    z <- numeric(length(ix)); z[keep] <- S[ix][keep] / sqrt(Vd[ix][keep])
    list(z = z, keep = keep)
  }
  cov <- matrix(0, p, 18); kept_sm <- matrix(FALSE, p, 5); kept_th <- matrix(FALSE, p, 9)
  for (q in seq_along(pre$cont)) {
    j <- pre$cont[q]
    o <- block(5L * (q - 1L) + 1:5); cov[j, 1:5] <- o$z; kept_sm[j, ] <- o$keep
    o <- single(pre$nsm + 9L * (q - 1L) + 1:9); cov[j, 6:14] <- o$z; kept_th[j, ] <- o$keep
  }
  cov[, 15] <- as.numeric(pre$binary); cov[, 16] <- pre$skew; cov[, 17] <- pre$lkurt
  cov[, 18] <- pmin(pmax(beta[-1] * pre$sdx, -10), 10) / 3
  npr <- pre$npr
  pair <- matrix(0, npr, 4); kept_pr <- logical(npr)
  if (npr) {
    o <- single(pre$nsm + pre$nth + seq_len(npr)); pair[, 1] <- o$z; kept_pr <- o$keep
    pair[, 2:3] <- pre$pflags; pair[, 4] <- pre$corr
  }
  off <- pre$nsm + pre$nth + npr
  st <- block(off + 1:2)
  se <- sqrt(sum((eta - mean(eta))^2) / (n - 1))
  glob <- c(st$z, log(n) - 5, p / 10, mean(y), se / 2, mean(pre$binary))
  f <- list(cov = cov, pair = pair, glob = glob, kept_sm = kept_sm, kept_th = kept_th, kept_pr = kept_pr, kept_st = st$keep)
  f$tmk <- dg2_mk_same(f, pre)
  f
}

dg2_logbf_g <- function(R, k) {
  if (k == 0) return(0)
  s2 <- DG2_LAM / k
  dg2_lse(-k / 2 * log1p(s2) + 0.5 * (s2 / (1 + s2)) * R) - log(length(DG2_LAM))
}

dg2_mk_same <- function(f, pre) {
  comps <- numeric(0); nc <- length(pre$cont)
  for (j in pre$cont) {
    zs <- f$cov[j, 1:5]; ks <- f$kept_sm[j, ]
    comps <- c(comps, log(DG2_W[["shape"]] * DG2_PI[["quad"]] / nc) + dg2_logbf_g(zs[1]^2, as.integer(ks[1])))
    comps <- c(comps, log(DG2_W[["shape"]] * DG2_PI[["smooth"]] / nc) + dg2_logbf_g(sum(zs^2), sum(ks)))
    kt <- f$kept_th[j, ]; zt <- f$cov[j, 6:14]
    th <- if (any(kt)) dg2_lse(vapply(which(kt), function(m) dg2_logbf_g(zt[m]^2, 1L), 0)) - log(sum(kt)) else 0
    comps <- c(comps, log(DG2_W[["shape"]] * DG2_PI[["thr"]] / nc) + th)
  }
  npr <- pre$npr
  if (npr) {
    bc <- pre$pflags[, 1] > 0; nbc <- sum(bc)
    for (q in seq_len(npr)) {
      wq <- if (nbc) DG2_W[["prod"]] * (if (bc[q]) 0.6 / nbc + 0.4 / npr else 0.4 / npr) else DG2_W[["prod"]] / npr
      comps <- c(comps, log(wq) + dg2_logbf_g(f$pair[q, 1]^2, as.integer(f$kept_pr[q])))
    }
  }
  comps <- c(comps, log(DG2_W[["link"]]) + dg2_logbf_g(sum(f$glob[1:2]^2), sum(f$kept_st)))
  dg2_lse(comps)
}

## ---------------- network ----------------
dg2_read_tensor <- function(file) {
  L <- readLines(file); dims <- as.integer(strsplit(L[1], " ")[[1]])
  v <- as.numeric(L[-1])
  if (length(dims) == 1L) return(v)
  matrix(v, dims[1], dims[2], byrow = TRUE)          # torch Linear weight: out x in, row-major
}
dg2_load_net <- function(dir) {
  nm <- sub("\\.txt$", "", list.files(dir, "\\.txt$"))
  stats::setNames(lapply(file.path(dir, paste0(nm, ".txt")), dg2_read_tensor), nm)
}

## FF: list of fits (dg2_fit outputs) of ONE data set. Returns the network output per fit.
dg2_forward <- function(net, FF) {
  N <- length(FF); p <- nrow(FF[[1]]$cov); P <- nrow(FF[[1]]$pair)
  relu <- function(x) pmax(x, 0)
  lin <- function(x, W, b) sweep(x %*% t(W), 2, b, "+")
  zc <- function(z) 4 * tanh(z / 4)
  pool <- function(H, m, N) {                         # sum and log-sum-exp over {0} and the m tokens, per fit
    k <- ncol(H); A <- array(H, c(m, N, k))           # rows of H: fit 1 tokens 1..m, fit 2 tokens 1..m, ...
    M <- matrix(0, N, k); for (t in seq_len(m)) M <- pmax(M, A[t, , ])
    E <- matrix(0, N, k); S <- matrix(0, N, k)
    for (t in seq_len(m)) { At <- matrix(A[t, , ], N, k); E <- E + exp(At - M); S <- S + At }
    list(sum = S, lse = M + log(exp(-M) + E))
  }
  T <- vapply(FF, function(f) f$tmk, 0)
  Cv <- do.call(rbind, lapply(FF, function(f) f$cov))
  if (P > 0) Pr <- do.call(rbind, lapply(FF, function(f) f$pair))
  Gl <- do.call(rbind, lapply(FF, function(f) f$glob))
  one <- function(sgn) {
    zz <- zc(sgn * Cv[, 1:14, drop = FALSE])
    H <- relu(lin(relu(lin(cbind(zz, zz^2, Cv[, 15:18, drop = FALSE]), net$cov1_w, net$cov1_b)), net$cov2_w, net$cov2_b))
    pc <- pool(H, p, N)
    if (P > 0) {
      zp <- zc(sgn * Pr[, 1])
      Hp <- relu(lin(relu(lin(cbind(zp, zp^2, Pr[, 2:4, drop = FALSE]), net$pair1_w, net$pair1_b)), net$pair2_w, net$pair2_b))
      pp <- pool(Hp, P, N)
    } else {
      k <- length(net$pair2_b); pp <- list(sum = matrix(0, N, k), lse = matrix(0, N, k))
    }
    zg <- zc(sgn * Gl[, 1:2, drop = FALSE])
    hin <- cbind(pc$sum, pc$lse, pp$sum, pp$lse, zg, zg^2, Gl[, 3:7, drop = FALSE], asinh(T))
    h <- relu(lin(relu(lin(hin, net$rho1_w, net$rho1_b)), net$rho2_w, net$rho2_b))
    drop(lin(h, net$rho3_w, net$rho3_b))
  }
  g <- (one(1) + one(-1)) / 2
  exp(net$alpha) * T + net$beta + g
}
