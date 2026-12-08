# dg21_prior.R -- the DG2.1 training prior in R (40_DG21_PLAN.md sec. 3b-3d): the prior declared in
# 32_DEEPGOF2_NETWORK_PLAN.md sec. 3 (implemented in Python in dg2_gen.py), with n log-uniform on [50, 500].
# Used by the corpus (dg21_corpus.R) and the in-prior exact-bootstrap check (dg21_run.R).
#
#   dg21_draw_design()             one design and its true null model (redrawn until 32's discard rule holds on the
#                                  defining null draw); returns X, eta0, p0 and the defining null outcome y0
#   dg21_draw_alt(des, poly)       one alternative outcome vector: a departure from the full prior (poly = FALSE) or from
#                                  its polynomial part (poly = TRUE: A1-quadratic, A2 two quadratics, B products,
#                                  D quadratic + product), scaled to sqrt-noncentrality t ~ U(2.5, 5) at the true null
# The caller sets RNGkind("L'Ecuyer-CMRG") and the seed; every draw follows sequentially from it.

DG21_TYPES <- c("unif", "norm", "t", "chisq", "bin")
DG21_FAMS <- c("A1", "A2", "B", "C", "D"); DG21_FAM_P <- c(.40, .15, .20, .15, .10)
DG21_SHAPES <- c("quad", "U", "sat", "thr", "bump"); DG21_SHAPE_P <- c(.35, .15, .20, .15, .15)

dg21_irls_ok <- function(X1s, y) {
  f <- tryCatch(suppressWarnings(stats::glm.fit(X1s, y, family = stats::binomial())), error = function(e) NULL)
  if (is.null(f) || !isTRUE(f$converged) || any(!is.finite(f$coefficients))) return(FALSE)
  max(abs(f$coefficients[-1])) <= 15                     # X1s has standardised columns: these are beta_j sd(x_j)
}

dg21_draw_design <- function(max_attempts = 200L) {
  for (attempt in seq_len(max_attempts)) {
    p <- sample.int(10L, 1L); n <- as.integer(round(exp(stats::runif(1, log(50), log(500)))))
    types <- sample(DG21_TYPES, p, replace = TRUE)
    if (all(types == "bin")) types[1] <- sample(DG21_TYPES[1:4], 1)
    rho <- if (stats::runif(1) < 0.5) 0 else stats::runif(1, 0, 0.6)
    g <- stats::rnorm(n); E <- matrix(stats::rnorm(n * p), n, p)
    L <- sqrt(rho) * g + sqrt(1 - rho) * E; U <- stats::pnorm(L)
    X <- matrix(0, n, p)
    for (j in seq_len(p)) X[, j] <- switch(types[j],
      unif = U[, j], norm = L[, j],
      t = stats::qt(U[, j], df = c(3, 4, 6, 10)[sample.int(4L, 1L)]),
      chisq = stats::qchisq(U[, j], df = c(1, 2, 4, 8)[sample.int(4L, 1L)]),
      bin = as.numeric(U[, j] < stats::runif(1, 0.15, 0.85)))
    a <- stats::rnorm(p) * (stats::runif(p) >= 0.3)
    if (!any(a != 0)) a[sample.int(p, 1L)] <- stats::rnorm(1)
    s <- exp(stats::runif(1, log(0.2), log(3))); e <- stats::runif(1, 0.08, 0.5); if (stats::runif(1) < 0.5) e <- 1 - e
    if (any(apply(X, 2, function(v) max(v) == min(v)))) next
    Z <- scale(X); U2 <- apply(X, 2, function(v) (rank(v) - 0.5) / n); U2 <- matrix(U2, n, p)
    eta_lin <- drop(Z %*% a); sdl <- stats::sd(eta_lin); if (sdl > 0) eta_lin <- eta_lin * s / sdl
    lo <- -30; hi <- 30
    for (it in 1:60) { mid <- (lo + hi) / 2; if (mean(stats::plogis(mid + eta_lin)) < e) lo <- mid else hi <- mid }
    eta0 <- (lo + hi) / 2 + eta_lin; p0 <- stats::plogis(eta0)
    y0 <- as.numeric(stats::runif(n) < p0)
    ev <- sum(y0); if (ev < 3 || n - ev < 3) next
    X1s <- cbind(1, Z)
    if (!dg21_irls_ok(X1s, y0)) next
    bin <- apply(X, 2, function(v) length(unique(v)) <= 2)
    return(list(X = X, Z = Z, U = U2, X1s = X1s, eta0 = eta0, p0 = p0, y0 = y0, n = n, p = p, types = types,
                bin = bin, cont = which(!bin), attempt = attempt))
  }
  stop("dg21_draw_design: no admissible design")
}

dg21_shape <- function(z, u, quad_only = FALSE) {
  sh <- if (quad_only) "quad" else DG21_SHAPES[sample.int(5L, 1L, prob = DG21_SHAPE_P)]
  d <- switch(sh, quad = z^2, U = abs(z - stats::runif(1, -1, 1)),
              sat = { a <- stats::runif(1, 1, 3); tanh(a * (z - stats::runif(1, -1, 1))) },
              thr = as.numeric(u > stats::runif(1, 0.1, 0.9)),
              bump = { cc <- stats::runif(1, 0.1, 0.9); ss <- stats::runif(1, 0.05, 0.25); exp(-(u - cc)^2 / (2 * ss^2)) })
  list(d = (if (stats::runif(1) < 0.5) 1 else -1) * d, shape = sh)
}

dg21_std1 <- function(d) { s <- stats::sd(d); if (s > 0) d / s else d }

dg21_draw_alt <- function(des, poly = FALSE) {
  Z <- des$Z; U <- des$U; cont <- des$cont; p <- des$p; bin <- des$bin; nc <- length(cont)
  pairs <- if (p >= 2) t(utils::combn(p, 2)) else matrix(0L, 0, 2)
  prod_pair <- function() {
    bc <- which(bin[pairs[, 1]] != bin[pairs[, 2]])
    q <- if (length(bc) && stats::runif(1) < 0.6) bc[sample.int(length(bc), 1L)] else sample.int(nrow(pairs), 1L)
    j <- pairs[q, 1]; k <- pairs[q, 2]
    list(d = Z[, j] * Z[, k], shape = if (bin[j] != bin[k]) "prod_bc" else if (bin[j]) "prod_bb" else "prod_cc")
  }
  pick1 <- function(v) v[sample.int(length(v), 1L)]
  feas <- c(nc >= 1, nc >= 2, p >= 2, !poly, p >= 2 && nc >= 1) * DG21_FAM_P
  fam <- DG21_FAMS[sample.int(5L, 1L, prob = feas / sum(feas))]
  w <- des$p0 * (1 - des$p0); X1s <- des$X1s
  Mi <- solve(crossprod(X1s * w, X1s))
  for (tr in 1:20) {
    if (fam == "A1") { j <- pick1(cont); o <- dg21_shape(Z[, j], U[, j], poly); d <- o$d; shape <- o$shape
    } else if (fam == "A2") { jk <- cont[sample.int(nc, 2L)]
      o1 <- dg21_shape(Z[, jk[1]], U[, jk[1]], poly); o2 <- dg21_shape(Z[, jk[2]], U[, jk[2]], poly)
      om <- stats::runif(1, 0.3, 1) * (if (stats::runif(1) < 0.5) 1 else -1)
      d <- dg21_std1(o1$d) + om * dg21_std1(o2$d); shape <- paste0(o1$shape, "+", o2$shape)
    } else if (fam == "B") { o <- prod_pair(); d <- (if (stats::runif(1) < 0.5) 1 else -1) * o$d; shape <- o$shape
    } else if (fam == "C") { th <- stats::runif(1, 0, 2 * pi); e0 <- des$eta0
      d <- cos(th) * 0.5 * e0^2 * (e0 >= 0) - sin(th) * 0.5 * e0^2 * (e0 < 0); shape <- "link"
    } else { j <- pick1(cont); o1 <- dg21_shape(Z[, j], U[, j], poly); o2 <- prod_pair()
      om <- stats::runif(1, 0.3, 1) * (if (stats::runif(1) < 0.5) 1 else -1)
      d <- dg21_std1(o1$d) + om * dg21_std1(o2$d); shape <- paste0(o1$shape, "+", o2$shape) }
    C <- crossprod(X1s, d * w); dwd <- sum(d * d * w); lam <- dwd - drop(crossprod(C, Mi %*% C))
    if (lam > 1e-8 * dwd) {
      t <- stats::runif(1, 2.5, 5); d <- d * t / sqrt(lam)
      y <- as.numeric(stats::runif(des$n) < stats::plogis(des$eta0 + d))
      return(list(y = y, fam = fam, shape = shape, t = t, poly = poly || (fam %in% c("B")) ||
                    (fam == "A1" && shape == "quad") || (fam == "A2" && shape == "quad+quad") ||
                    (fam == "D" && startsWith(shape, "quad+"))))
    }
  }
  NULL
}
