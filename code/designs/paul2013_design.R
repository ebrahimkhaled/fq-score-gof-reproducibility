# paul2013_design.R -- the Paul, Pennell & Lemeshow (2013) simulation design (Stat Med 32:67-80, sec. 3.1 and Table I,
# pp. 70-71), with the nulls declared in 45_CONFIRM_PLAN.md sec. 3.
#   X1, X2 ~ N(0, 1), Z ~ Binomial(1, .5), all independent; y ~ Binomial(1, plogis(true logit)); fitted y ~ X1.
#   Models (Table I): M1 -2 + X1 + .2 X1^2 + Z - 2 Z X1; M2 2 + X1 + Z + .5 Z X1; M3 X1 + Z + .5 Z X1; M4 X1 + .2 X1^2;
#   M5 X1 + .2 X1^2 + X2; M6 -3 - X1 - .2 X1^2. Nulls (ours): N1 -2 + X1; N2 2 + X1; N3 X1; N4 -3 - X1.
# make_paul(cell, n, seed): RNGkind("L'Ecuyer-CMRG"); set.seed(seed); then, in this order, X1 = rnorm(n),
# X2 = rnorm(n), Z = rbinom(n, 1, .5), y = rbinom(n, 1, plogis(logit)). Every cell draws all three covariates, so a
# data set depends only on (cell, n, seed). Returns x (data.frame with X1 only: X2 and Z are unobserved), y, truth.

paul_logit <- function(cell, X1, X2, Z) switch(cell,
  M1 = -2 + X1 + 0.2 * X1^2 + Z - 2 * Z * X1,
  M2 = 2 + X1 + Z + 0.5 * Z * X1,
  M3 = X1 + Z + 0.5 * Z * X1,
  M4 = X1 + 0.2 * X1^2,
  M5 = X1 + 0.2 * X1^2 + X2,
  M6 = -3 - X1 - 0.2 * X1^2,
  N1 = -2 + X1,
  N2 = 2 + X1,
  N3 = X1,
  N4 = -3 - X1,
  stop("unknown Paul cell: ", cell))

make_paul <- function(cell, n, seed) {
  RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
  X1 <- stats::rnorm(n); X2 <- stats::rnorm(n); Z <- stats::rbinom(n, 1, 0.5)
  eta <- paul_logit(cell, X1, X2, Z)
  y <- stats::rbinom(n, 1, stats::plogis(eta))
  list(x = data.frame(X1 = X1), y = y, truth = list(cell = cell, eta = eta, X2 = X2, Z = Z))
}

## data seed (45 sec. 4): 7,100,000 + 100,000 nidx + 10,000 c + rep; nidx = 1, 2, 3 for n = 100, 500, 1000;
## c = 0-5 for M1-M6 and 6-9 for N1-N4
paul_seed <- function(cell, n, rep) {
  c <- match(cell, c(paste0("M", 1:6), paste0("N", 1:4))) - 1L
  7100000L + 100000L * match(n, c(100L, 500L, 1000L)) + 10000L * c + as.integer(rep)
}
