# The third benchmark: Canary, Blizzard, Barry, Hosmer and Quinn, "A comparison of the Hosmer-Lemeshow,
# Pigeon-Heyse, and Tsiatis goodness-of-fit tests for binary logistic regression under two grouping methods",
# Communications in Statistics - Simulation and Computation (online 2015), doi 10.1080/03610918.2015.1017583.
# Design tables read from the accepted manuscript (local copy in the Research Hub):
#   Table 1, p. 33 (settings 1-12: covariates and coefficients); Table 2a/2b, p. 34 (power settings);
#   text p. 14-15 (outcome rule, n = 500 and 100, r = 10,000). See 30_THIRD_BENCHMARK_READY.md.
#
# make_canary(cell, n, seed) returns list(x, y, fit_formula, truth).
#   * x holds the BASE covariates only (x1, x2, x3 ...). Derived terms of a fitted model (x1^2, x1*x2) are
#     written in fit_formula, never stored as columns.
#   * Null cells "Ck_null": the fitted model is the true model (Table 1).
#   * Power cells "Ck_pow": the fitted model omits the term listed in Table 2a; links C13-C17 (Table 2b).
# Every call sets RNGkind("L'Ecuyer-CMRG") before set.seed(seed).

stukel_h <- function(eta, a1, a2) {          # Stukel (1988) generalized logistic transform
  h <- eta; up <- eta >= 0; lo <- !up
  if (a1 > 0) h[up] <- (exp(a1 * eta[up]) - 1) / a1
  if (a1 < 0) h[up] <- -log(1 - a1 * eta[up]) / a1
  ae <- abs(eta[lo])
  if (a2 > 0) h[lo] <- -(exp(a2 * ae) - 1) / a2
  if (a2 < 0) h[lo] <- log(1 - a2 * ae) / a2
  h
}

# Table 1 coefficients exactly as printed (beta0, beta1, ...)
CANARY_BETA <- list(
  C1 = c(0, 0.80), C2 = c(-4.90, 0.65), C3 = c(0, 0.69, 0.10),
  C4 = c(-1.963, 0.982, 0.218), C5 = c(-3.232, 0.558, 0.500),
  C6 = c(0, 0.267, 0.267, 0.217), C7 = c(-1.792, 0.135, 0.027, 0.090),
  C8 = c(-1.792, 0.135, 1.117, 0.372), C9 = c(0, 0.3, 0.3, 0.3),
  C10 = c(-2, 0.3, 0.3, 0.3, 0.3), C11 = c(-2, 0.3, 0.3, 0.3, 0.1),
  C12 = c(-1.25, 0.50, -2.75, 0.75, 1.25))
# Table 2b (x ~ U(-3,3), beta0 = 0, beta1 = 0.8)
CANARY_LINKS <- list(C13 = c(0.165, 0.165), C14 = c(-1, -1), C15 = c(1, 1),
                     C16 = c(0.62, -0.037), C17 = c(-1, 1))
CANARY_LINK_NAMES <- c(C13 = "probit", C14 = "long tails", C15 = "short tails",
                       C16 = "complementary log-log", C17 = "asymmetric long-short tail")

canary_cells <- function() {
  pub <- "100;500"; plan <- "50;100;200;500"
  t1 <- "Canary et al., Table 1, p. 33"; t2a <- "Canary et al., Tables 1 and 2a, pp. 33-34"; t2b <- "Canary et al., Table 2b, p. 34"
  dup <- c(C4_pow = "same model as Hosmer 1997 quadratic J = .05 and Liu S1 at C = .218",
           C8_pow = "same model as Hosmer 1997 interaction I = .5 (version b) and Liu S3 base",
           C9_pow = "same model as Liu S4 at C = .3",
           C13_pow = "= Hosmer 1997 L_probit", C14_pow = "= Hosmer 1997 L_long", C15_pow = "= Hosmer 1997 L_short",
           C16_pow = "= Hosmer 1997 L_cloglog", C17_pow = "= Hosmer 1997 L_asym")
  full <- c(C1 = "y ~ x1", C2 = "y ~ x1", C3 = "y ~ x1 + x2", C4 = "y ~ x1 + I(x1^2)", C5 = "y ~ x1 + I(x1^2)",
            C6 = "y ~ x1 + x2 + x3", C7 = "y ~ x1 + x2 + x1:x2", C8 = "y ~ x1 + x2 + x1:x2", C9 = "y ~ x1 + x2 + x1:x2",
            C10 = "y ~ x1 + x2 + x3 + I(x1^2)", C11 = "y ~ x1 + x2 + x3 + I(x1^2)", C12 = "y ~ x1 + x2 + x3 + x1:x2")
  red <- c(C4 = "y ~ x1", C6 = "y ~ x1 + x2", C8 = "y ~ x1 + x2", C9 = "y ~ x1 + x2",
           C10 = "y ~ x1 + x2 + x3", C12 = "y ~ x1 + x2 + x3")
  cov <- c(C1 = "x1 ~ U(-3,3)", C2 = "x1 ~ chi2(4)", C3 = "x1 ~ Ber(.5); x2 | x1 ~ U(2 x1 - 6, 2 x1 + 2)",
           C4 = "x1 ~ U(-3,3)", C5 = "x1 ~ U(-3,3)", C6 = "x1 ~ U(-6,6), x2 ~ N(0, var 2.25), x3 ~ chi2(4)",
           C7 = "x1 ~ U(-3,3), x2 ~ Ber(.5)", C8 = "x1 ~ U(-3,3), x2 ~ Ber(.5)", C9 = "x1, x2 ~ U(-3,3)",
           C10 = "x1 ~ U(-3,3), x2 ~ N(0, var 2.25), x3 ~ chi2(4)", C11 = "x1 ~ U(-3,3), x2 ~ N(0, var 2.25), x3 ~ chi2(4)",
           C12 = "x1 ~ U(1,3), x2 ~ Ber(.5), x3 ~ Ber(.5)")
  rows <- list()
  for (k in names(CANARY_BETA)) {
    rows[[length(rows) + 1]] <- data.frame(cell_id = paste0(k, "_null"), setting = k, family = "null",
      covariates = cov[[k]], coefficients = paste(CANARY_BETA[[k]], collapse = ", "), fitted_formula = full[[k]],
      n_published = if (k %in% c("C4","C7","C8","C9","C10","C12")) pub else "500", n_planned = plan,
      source = t1, note = "", stringsAsFactors = FALSE)
  }
  for (k in names(red)) {
    id <- paste0(k, "_pow")
    rows[[length(rows) + 1]] <- data.frame(cell_id = id, setting = k,
      family = switch(k, C4 = "omitted quadratic", C6 = "omitted covariate (chi2(4))", C8 = "omitted interaction (binary moderator)",
                      C9 = "omitted interaction (continuous)", C10 = "omitted quadratic (4 covariates)",
                      C12 = "omitted interaction (crossing binary moderator, extra binary covariate)"),
      covariates = cov[[k]], coefficients = paste(CANARY_BETA[[k]], collapse = ", "), fitted_formula = red[[k]],
      n_published = pub, n_planned = plan, source = t2a, note = if (id %in% names(dup)) dup[[id]] else "", stringsAsFactors = FALSE)
  }
  for (k in names(CANARY_LINKS)) {
    id <- paste0(k, "_pow")
    rows[[length(rows) + 1]] <- data.frame(cell_id = id, setting = k, family = paste("link:", CANARY_LINK_NAMES[[k]]),
      covariates = "x1 ~ U(-3,3); eta = 0.8 x1", coefficients = paste0("a1 = ", CANARY_LINKS[[k]][1], ", a2 = ", CANARY_LINKS[[k]][2]),
      fitted_formula = "y ~ x1", n_published = "500 (100 for some)", n_planned = plan, source = t2b, note = dup[[id]],
      stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}

make_canary <- function(cell, n, seed) {
  RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
  parts <- strsplit(cell, "_")[[1]]; k <- parts[1]; kind <- parts[2]
  if (k %in% names(CANARY_LINKS)) {
    if (kind != "pow") stop("link settings are power cells only")
    x1 <- runif(n, -3, 3); a <- CANARY_LINKS[[k]]
    eta <- stukel_h(0.8 * x1, a[1], a[2])
    p <- plogis(eta); y <- as.integer(runif(n) <= p)
    return(list(x = data.frame(x1 = x1), y = y, fit_formula = y ~ x1,
                truth = list(cell = cell, eta = eta, p = p, a = a)))
  }
  b <- CANARY_BETA[[k]]; if (is.null(b)) stop("unknown cell: ", cell)
  x <- switch(k,
    C1 = data.frame(x1 = runif(n, -3, 3)),
    C2 = data.frame(x1 = rchisq(n, 4)),
    C3 = { x1 <- rbinom(n, 1, 0.5); data.frame(x1 = x1, x2 = runif(n, 2 * x1 - 6, 2 * x1 + 2)) },
    C4 = , C5 = data.frame(x1 = runif(n, -3, 3)),
    C6 = data.frame(x1 = runif(n, -6, 6), x2 = rnorm(n, 0, 1.5), x3 = rchisq(n, 4)),
    C7 = , C8 = data.frame(x1 = runif(n, -3, 3), x2 = rbinom(n, 1, 0.5)),
    C9 = data.frame(x1 = runif(n, -3, 3), x2 = runif(n, -3, 3)),
    C10 = , C11 = data.frame(x1 = runif(n, -3, 3), x2 = rnorm(n, 0, 1.5), x3 = rchisq(n, 4)),
    C12 = data.frame(x1 = runif(n, 1, 3), x2 = rbinom(n, 1, 0.5), x3 = rbinom(n, 1, 0.5)))
  eta <- switch(k,
    C1 = , C2 = b[1] + b[2] * x$x1,
    C3 = b[1] + b[2] * x$x1 + b[3] * x$x2,
    C4 = , C5 = b[1] + b[2] * x$x1 + b[3] * x$x1^2,
    C6 = b[1] + b[2] * x$x1 + b[3] * x$x2 + b[4] * x$x3,
    C7 = , C8 = , C9 = b[1] + b[2] * x$x1 + b[3] * x$x2 + b[4] * x$x1 * x$x2,
    C10 = , C11 = b[1] + b[2] * x$x1 + b[3] * x$x2 + b[4] * x$x3 + b[5] * x$x1^2,
    C12 = b[1] + b[2] * x$x1 + b[3] * x$x2 + b[4] * x$x3 + b[5] * x$x1 * x$x2)
  p <- plogis(eta)
  y <- as.integer(runif(n) <= p)          # Canary et al. p. 15: y = I(pi > u), u ~ U(0,1)
  cells <- canary_cells()
  f <- cells$fitted_formula[cells$cell_id == cell]
  if (!length(f)) stop("unknown cell: ", cell)
  list(x = x, y = y, fit_formula = as.formula(f), truth = list(cell = cell, eta = eta, p = p, beta = b))
}
