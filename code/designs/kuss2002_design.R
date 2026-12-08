# kuss2002_design.R -- Kuss (2002) Stat Med 21:3789-3801, sec. 4 and Tables I-II, on its exactly stated parts
# (45_CONFIRM_PLAN.md sec. 3 backup list and Amendment A): constant constellations only.
#   M individual observations in N = M / m covariate patterns, each pattern drawn once and replicated m times;
#   m in {1, 2, 5, 10}; M in {100, 500}. Outcomes are independent Bernoulli draws per observation.
# Cells (c):
#   0 KA_miss  missing covariate: logit = .405 x1 + .223 x2, x1, x2 iid U(-6, 6); fitted intercept + x1
#   1 KA_od    overdispersion: logit = b0 + .405 x1, x1 ~ U(-6, 6), b0 ~ N(0, .323) drawn once per pattern (variance
#              .323, mean 0; the normal law and the per-pattern draw are our declared reading); fitted intercept + x1
#   2 KA_clog  cloglog link: log(-log(1 - pi)) = .405 x1, x1 ~ U(-6, 6); fitted intercept + x1
#   3 KN_unif  null: logit = .693 x1, x1 ~ U(-6, 6); fitted intercept + x1
#   4 KN_norm  null: logit = .693 x1, x1 ~ N(0, 1); fitted intercept + x1
#   5 KN_3cov  null: logit = .223 x1 + .405 x2 + .693 x3, iid N(0, 1); fitted intercept + x1 + x2 + x3
# Not run (formula lost in the digest; PDF not fetched): the wrong-functional-form alternative and the "logit 0" null.
# make_kuss(cell, M, m, seed): RNGkind("L'Ecuyer-CMRG"); set.seed(seed); then, in this order: the pattern covariates
# (column by column, N values each), the random intercepts (KA_od only), then y = rbinom(M, 1, pi) over the M rows
# (pattern 1's m rows first, then pattern 2's, ...).

KUSS_CELLS <- c("KA_miss", "KA_od", "KA_clog", "KN_unif", "KN_norm", "KN_3cov")

make_kuss <- function(cell, M, m, seed) {
  RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
  N <- M %/% m; if (N * m != M) stop("M must be a multiple of m")
  u6 <- function(k) stats::runif(k, -6, 6)
  if (cell == "KA_miss") { P <- cbind(x1 = u6(N), x2 = u6(N)); eta <- 0.405 * P[, "x1"] + 0.223 * P[, "x2"]; pr <- stats::plogis(eta); fit_cols <- "x1"
  } else if (cell == "KA_od") { P <- cbind(x1 = u6(N)); b0 <- stats::rnorm(N, 0, sqrt(0.323)); pr <- stats::plogis(b0 + 0.405 * P[, "x1"]); fit_cols <- "x1"
  } else if (cell == "KA_clog") { P <- cbind(x1 = u6(N)); pr <- 1 - exp(-exp(0.405 * P[, "x1"])); fit_cols <- "x1"
  } else if (cell == "KN_unif") { P <- cbind(x1 = u6(N)); pr <- stats::plogis(0.693 * P[, "x1"]); fit_cols <- "x1"
  } else if (cell == "KN_norm") { P <- cbind(x1 = stats::rnorm(N)); pr <- stats::plogis(0.693 * P[, "x1"]); fit_cols <- "x1"
  } else if (cell == "KN_3cov") { P <- cbind(x1 = stats::rnorm(N), x2 = stats::rnorm(N), x3 = stats::rnorm(N))
    pr <- stats::plogis(0.223 * P[, "x1"] + 0.405 * P[, "x2"] + 0.693 * P[, "x3"]); fit_cols <- c("x1", "x2", "x3")
  } else stop("unknown Kuss cell: ", cell)
  rows <- rep(seq_len(N), each = m)
  y <- stats::rbinom(M, 1, pr[rows])
  list(x = as.data.frame(P[rows, fit_cols, drop = FALSE]), y = y, pattern = rows,
       truth = list(cell = cell, M = M, m = m, N = N, pr = pr[rows]))
}

## data seed (45 sec. 4): 7,600,000 + 200,000 nidx + 20,000 c + 2,000 mi + rep; nidx = 1, 2 for M = 100, 500;
## c = 0-5 as above; mi = 0-3 for m = 1, 2, 5, 10
kuss_seed <- function(cell, M, m, rep)
  7600000L + 200000L * match(M, c(100L, 500L)) + 20000L * (match(cell, KUSS_CELLS) - 1L) + 2000L * (match(m, c(1L, 2L, 5L, 10L)) - 1L) + as.integer(rep)
