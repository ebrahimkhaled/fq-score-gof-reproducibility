# FQ and FQ-R goodness-of-fit tests for binary logistic regression.
#
# fq_test(fit)   Rao score test of a fitted logistic model against all squares of its non-binary
#                covariates and all pairwise products of its covariates. Chi-square reference when
#                n / df >= 5, parametric bootstrap otherwise. Also returns the standardized score
#                component of every added term, which ranks the terms the model is missing.
# fqr_test(fit)  FQ-R: when at least half of the observations share their covariate pattern, the
#                bootstrap minimum p-value of FQ and Farrington's (1996) standardized statistic;
#                otherwise the same as fq_test().
#
# `fit` is a glm with family = binomial and a 0/1 response, fitted with an intercept.
# Only base R is needed.

# ---- pieces shared by both tests ---------------------------------------------------------------

model_parts <- function(fit) {
  X1 <- stats::model.matrix(fit)
  if (!"(Intercept)" %in% colnames(X1)) stop("the model needs an intercept")
  y <- as.numeric(stats::model.response(stats::model.frame(fit)))
  if (!all(y %in% c(0, 1))) stop("the response must be coded 0/1")
  X <- X1[, colnames(X1) != "(Intercept)", drop = FALSE]
  list(X1 = X1, X = X, y = y, pi = as.numeric(stats::fitted(fit)))
}

# squares of the non-binary covariates and products of all pairs, centred and scaled
quadratic_terms <- function(X) {
  n <- nrow(X); p <- ncol(X); nm <- colnames(X)
  wide <- apply(X, 2, function(v) length(unique(v)) > 2)
  Z <- X[, wide, drop = FALSE]^2
  colnames(Z) <- if (any(wide)) paste0(nm[wide], "^2") else character(0)
  if (p >= 2) {
    pairs <- utils::combn(p, 2)
    prods <- X[, pairs[1, ], drop = FALSE] * X[, pairs[2, ], drop = FALSE]
    colnames(prods) <- paste(nm[pairs[1, ]], nm[pairs[2, ]], sep = " x ")
    Z <- cbind(Z, prods)
  }
  Z <- scale(Z)
  Z[, colSums(is.finite(Z)) == n, drop = FALSE]     # constant columns (e.g. two dummies of one factor) drop out
}

# Rao statistic R, its df, and the standardized components, for outcome y with fitted risks pi
rao_quadratic <- function(Z, X1, y, pi) {
  w <- pi * (1 - pi)
  info_inv <- solve(crossprod(X1 * w, X1))
  cross <- crossprod(X1 * w, Z)
  S <- drop(crossprod(Z, y - pi))
  V <- crossprod(Z * w, Z) - crossprod(cross, info_inv %*% cross)
  eig <- eigen((V + t(V)) / 2, symmetric = TRUE)
  keep <- eig$values > 1e-8 * max(eig$values, 0)
  u <- drop(crossprod(eig$vectors[, keep, drop = FALSE], S))
  list(R = sum(u^2 / eig$values[keep]), df = sum(keep), z = S / sqrt(pmax(diag(V), 1e-12)))
}

# Farrington's standardized statistic over covariate patterns
farrington_z <- function(groups, X1, y, pi) {
  m <- groups$size; first <- groups$first
  P <- pmin(pmax(pi[first], 1e-6), 1 - 1e-6)
  events <- tabulate(groups$id[y == 1], nbins = length(m))
  v <- m * P * (1 - P); res <- events - m * P
  XF <- sum((res^2 - (1 - 2 * P) * res) / v)
  J <- length(m); k <- ncol(X1)
  var_XF <- 2 * (1 - k / J) * sum((m - 1) / m)
  if (var_XF <= 0) return(NA_real_)
  Xu <- X1[first, , drop = FALSE]
  hat <- v * rowSums((Xu %*% solve(crossprod(Xu, v * Xu))) * Xu)
  (XF - (J - k + sum(hat / m))) / sqrt(var_XF)
}

covariate_patterns <- function(X1) {
  key <- apply(round(X1, 10), 1, paste, collapse = "\r")
  id <- match(key, unique(key))
  list(id = id, size = tabulate(id), first = !duplicated(id))
}

# B parametric-bootstrap refits; `stat` maps (y, pi) to a vector of statistics; failed refits give +Inf
bootstrap_stats <- function(parts, B, stat) {
  out <- matrix(Inf, B, length(stat(parts$y, parts$pi)))
  for (b in seq_len(B)) {
    y_star <- stats::rbinom(length(parts$pi), 1, parts$pi)
    refit <- tryCatch(suppressWarnings(stats::glm.fit(parts$X1, y_star, family = stats::binomial())),
                      error = function(e) NULL)
    if (is.null(refit) || !all(is.finite(refit$coefficients))) next
    s <- tryCatch(stat(y_star, refit$fitted.values), error = function(e) NULL)
    if (!is.null(s)) out[b, ] <- ifelse(is.finite(s), s, Inf)
  }
  out
}

boot_p <- function(observed, replicates) (1 + sum(replicates >= observed)) / (length(replicates) + 1)

# ---- the two tests --------------------------------------------------------------------------------

fq_test <- function(fit, B = 999, min_ratio = 5) {
  parts <- model_parts(fit)
  Z <- quadratic_terms(parts$X)
  obs <- rao_quadratic(Z, parts$X1, parts$y, parts$pi)
  n <- length(parts$y)
  if (obs$df == 0) stop("no squares or products to test")
  if (n / obs$df >= min_ratio) {
    p <- stats::pchisq(obs$R, obs$df, lower.tail = FALSE); reference <- "chi-square"
  } else {
    reps <- bootstrap_stats(parts, B, function(y, pi) rao_quadratic(Z, parts$X1, y, pi)$R)
    p <- boot_p(obs$R, reps[, 1]); reference <- paste0("bootstrap (B = ", B, ")")
  }
  structure(list(statistic = obs$R, df = obs$df, p.value = p, reference = reference,
                 components = obs$z[order(-abs(obs$z))]),
            class = "fq_test")
}

fqr_test <- function(fit, B = 999, min_share = 0.5, min_ratio = 5) {
  parts <- model_parts(fit)
  groups <- covariate_patterns(parts$X1)
  share <- sum(groups$size[groups$size >= 2]) / length(parts$y)
  if (share < min_share) {
    out <- fq_test(fit, B = B, min_ratio = min_ratio)
    out$share <- share; out$branch <- "unreplicated (FQ)"
    return(out)
  }
  Z <- quadratic_terms(parts$X)
  both <- function(y, pi) c(rao_quadratic(Z, parts$X1, y, pi)$R, farrington_z(groups, parts$X1, y, pi))
  T_all <- rbind(both(parts$y, parts$pi), bootstrap_stats(parts, B, both))
  T_all[!is.finite(T_all)] <- Inf
  # p-value of every fit within the B + 1 values, column by column; then the minimum over the two
  p_each <- apply(T_all, 2, function(v) vapply(v, function(t) sum(v >= t), 0) / length(v))
  q <- apply(p_each, 1, min)
  obs <- rao_quadratic(Z, parts$X1, parts$y, parts$pi)
  structure(list(statistic = c(R = T_all[1, 1], Z_F = T_all[1, 2]), df = obs$df,
                 p.value = (1 + sum(q[-1] <= q[1])) / length(q),
                 reference = paste0("bootstrap minimum p-value (B = ", B, ")"),
                 share = share, branch = "replicated (FQ + Farrington)",
                 components = obs$z[order(-abs(obs$z))]),
            class = "fq_test")
}

print.fq_test <- function(x, top = 3, ...) {
  cat("Goodness of fit,", if (is.null(x$branch)) "FQ" else paste("FQ-R,", x$branch), "\n")
  cat(sprintf("  statistic %s, df %d, p-value %.4g (%s)\n",
              paste(sprintf("%.3f", x$statistic), collapse = " / "), x$df, x$p.value, x$reference))
  if (!is.null(x$share)) cat(sprintf("  share of observations in repeated patterns: %.2f\n", x$share))
  k <- min(top, length(x$components))
  cat("  largest standardized components:\n")
  cat(sprintf("    %-30s %7.2f\n", names(x$components)[seq_len(k)], x$components[seq_len(k)]), sep = "")
  invisible(x)
}
