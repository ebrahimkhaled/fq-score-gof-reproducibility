# kuss2002_mixed.R -- Kuss (2002) generators for any constellation of pattern sizes (47_RA_PLAN.md sec. 3).
# The cells and their laws are those of kuss2002_design.R (sourced here, unchanged). A constellation is a vector of
# pattern sizes that sums to M:
#   "1", "2", "5", "10"  constant m (N = M / m patterns of size m), exactly as make_kuss();
#   "1-2"                half of the patterns of size 1 and half of size 2 (Kuss sec. 4);
#   "1-10"               64% of the patterns of size 1, 21% of size 2, 9% of size 5, 6% of size 10 (Kuss sec. 4).
# Mixed counts use the largest-remainder rule written into 47 sec. 9 (kuss_sizes() below), so that the sizes sum
# exactly to M. Patterns are drawn i.i.d., so the order in which sizes are given to patterns does not matter; sizes are
# assigned in increasing order (all size-1 patterns first).
# make_kuss_con(cell, M, con, seed): RNGkind("L'Ecuyer-CMRG"); set.seed(seed); then, in this order, the pattern
# covariates (column by column, N values each), the random intercepts (KA_od only), then y over the M rows (pattern 1's
# rows first). For a constant constellation it returns exactly what make_kuss(cell, M, m, seed) returns.

source(file.path(HERE, "code", "designs", "kuss2002_design.R"))

KUSS_CONS <- c("1", "2", "5", "10", "1-2", "1-10")

## pattern counts per size (largest remainder): quotas q_k = s_k * N*, with N* = M / sum(s_k * size_k);
## n_k = floor(q_k); then, in decreasing order of the remainders q_k - n_k (ties: larger size first), one more pattern of
## size k is added if it still fits in the observations left; any observations still left become size-1 patterns.
kuss_counts <- function(M, con) {
  if (con %in% c("1", "2", "5", "10")) { m <- as.integer(con); return(stats::setNames(M %/% m, con)) }
  sz <- if (con == "1-2") c(1L, 2L) else c(1L, 2L, 5L, 10L)
  s <- if (con == "1-2") c(0.5, 0.5) else c(0.64, 0.21, 0.09, 0.06)
  q <- s * M / sum(s * sz); n <- floor(q); left <- M - sum(n * sz)
  for (k in order(-(q - n), -sz)) if (sz[k] <= left) { n[k] <- n[k] + 1; left <- left - sz[k] }
  n[1] <- n[1] + left                                       # size 1 is first in sz
  stopifnot(sum(n * sz) == M)
  stats::setNames(as.integer(n), sz)
}
kuss_sizes <- function(M, con) { n <- kuss_counts(M, con); rep(as.integer(names(n)), n) }

make_kuss_con <- function(cell, M, con, seed) {
  sizes <- kuss_sizes(M, con)
  RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
  N <- length(sizes)
  u6 <- function(k) stats::runif(k, -6, 6)
  if (cell == "KA_miss") { P <- cbind(x1 = u6(N), x2 = u6(N)); pr <- stats::plogis(0.405 * P[, "x1"] + 0.223 * P[, "x2"]); fit_cols <- "x1"
  } else if (cell == "KA_od") { P <- cbind(x1 = u6(N)); b0 <- stats::rnorm(N, 0, sqrt(0.323)); pr <- stats::plogis(b0 + 0.405 * P[, "x1"]); fit_cols <- "x1"
  } else if (cell == "KA_clog") { P <- cbind(x1 = u6(N)); pr <- 1 - exp(-exp(0.405 * P[, "x1"])); fit_cols <- "x1"
  } else if (cell == "KN_unif") { P <- cbind(x1 = u6(N)); pr <- stats::plogis(0.693 * P[, "x1"]); fit_cols <- "x1"
  } else if (cell == "KN_norm") { P <- cbind(x1 = stats::rnorm(N)); pr <- stats::plogis(0.693 * P[, "x1"]); fit_cols <- "x1"
  } else if (cell == "KN_3cov") { P <- cbind(x1 = stats::rnorm(N), x2 = stats::rnorm(N), x3 = stats::rnorm(N))
    pr <- stats::plogis(0.223 * P[, "x1"] + 0.405 * P[, "x2"] + 0.693 * P[, "x3"]); fit_cols <- c("x1", "x2", "x3")
  } else stop("unknown Kuss cell: ", cell)
  rows <- rep(seq_len(N), times = sizes)
  y <- stats::rbinom(M, 1, pr[rows])
  list(x = as.data.frame(P[rows, fit_cols, drop = FALSE]), y = y, pattern = rows,
       truth = list(cell = cell, M = M, con = con, N = N, sizes = sizes, pr = pr[rows]))
}

## P6 seeds (47 sec. 8; written into 47 sec. 9): main data 8,300,000 + 200,000 Midx + 20,000 c + 2,000 ci + rep, with
## Midx = 1, 2 for M = 100, 500; c = 0-5 in KUSS_CELLS order; ci = 0-5 in KUSS_CONS order; refits = data + 2,080,000,000.
## Farrington validation: 9,100,000 + 100,000 Midx + 10,000 c + 1,000 ci + rep (alternatives c = 0-2, rep <= 400).
## Generator fingerprints: 9,050,001-9,050,020.
p6_seed <- function(cell, M, con, rep)
  8300000L + 200000L * match(M, c(100L, 500L)) + 20000L * (match(cell, KUSS_CELLS) - 1L) + 2000L * (match(con, KUSS_CONS) - 1L) + as.integer(rep)
p6_val_seed <- function(cell, M, con, rep)
  9100000L + 100000L * match(M, c(100L, 500L)) + 10000L * (match(cell, KUSS_CELLS) - 1L) + 1000L * (match(con, KUSS_CONS) - 1L) + as.integer(rep)
