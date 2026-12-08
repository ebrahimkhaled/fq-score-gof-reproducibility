# s3_common.R -- the departure distribution of the ceiling check (15_CEILING_CHECK.md section 0).
# Sourced by s3_bank.R and s3_ceiling.R; never run on its own.
#
# A departure is a parameter list with a family F1..F5; it becomes a function on a covariate pair
# through eval_one() (one function) or eval_bank() (a whole bank, vectorised per family). Both take
# the pair's standardised covariates (za, zb) and rank coordinates (ua, ub) from the data set itself.

KINDS1 <- c("quad", "cubic", "prod", "sine", "bump", "step", "abs", "indexq", "indexs")
PR1    <- c(.15, .10, .15, .12, .12, .10, .06, .10, .10)

draw_dep <- function(fam) {
  sg <- sample(c(-1, 1), 1)
  switch(fam,
    F1 = list(fam = "F1", terms = lapply(seq_len(sample(1:3, 1)), function(k) list(
      kind = sample(KINDS1, 1, prob = PR1), i = sample(1:2, 1), w = runif(1, .5, 3), ph = runif(1, 0, 2 * pi),
      mu = runif(1, -2, 2), s = runif(1, .15, .8), t = runif(1, -1, 1),
      c = sample(c(-1, 1), 1) * runif(1, .5, 1.5), th = runif(1, 0, 2 * pi)))),
    F2 = list(fam = "F2", side = sample(1:2, 1), t = runif(1, .10, .90), sg = sg),
    F3 = list(fam = "F3", qa = runif(1, .05, .50), qb = runif(1, .05, .50), oa = sample(c(-1, 1), 1),
              ob = sample(c(-1, 1), 1), sg = sg),
    F4 = list(fam = "F4", ca = runif(1, .05, .95), cb = runif(1, .05, .95), s = runif(1, .05, .30), sg = sg),
    F5 = list(fam = "F5", v = sample(1:3, 1), f = runif(1, .5, 4), ph = runif(1, 0, 2 * pi)))
}

## a printable key of the parameters, used to assert that no data-set departure is a bank function
dep_key <- function(p) paste(p$fam, paste(sprintf("%.17g", unlist(p[setdiff(names(p), c("fam", "terms"))])), collapse = ","),
  if (!is.null(p$terms)) paste(vapply(p$terms, function(t) paste(t$kind, paste(sprintf("%.17g", unlist(t[-1])), collapse = ",")), ""),
                               collapse = "|") else "")

f1_value <- function(p, za, zb) {
  Z <- cbind(za, zb); d <- 0
  for (t in p$terms) {
    xi <- Z[, t$i]; eta <- cos(t$th) * za + sin(t$th) * zb
    d <- d + t$c * switch(t$kind, quad = xi^2, cubic = xi^3 / 3, prod = za * zb, sine = sin(t$w * xi + t$ph),
      bump = exp(-(xi - t$mu)^2 / t$s), step = as.numeric(xi > t$t), abs = abs(xi),
      indexq = (eta - mean(eta))^2 / 2, indexs = sin(t$w * eta))
  }
  if (length(d) == 1L) rep(d, length(za)) else d
}

eval_one <- function(p, za, zb, ua, ub) switch(p$fam,
  F1 = f1_value(p, za, zb),
  F2 = p$sg * as.numeric((if (p$side == 1) ua else ub) > p$t),
  F3 = p$sg * as.numeric((if (p$oa > 0) ua > 1 - p$qa else ua < p$qa) & (if (p$ob > 0) ub > 1 - p$qb else ub < p$qb)),
  F4 = p$sg * exp(-((ua - p$ca)^2 + (ub - p$cb)^2) / (2 * p$s^2)),
  F5 = sin(2 * pi * p$f * switch(p$v, ua, ub, (ua + ub) / 2) + p$ph))

## bank: list(F1 = list of parameter lists, F2..F5 = data frames of parameters). Returns n x K_total.
eval_bank <- function(bank, za, zb, ua, ub) {
  n <- length(za)
  out <- list()
  out$F1 <- vapply(bank$F1, function(p) f1_value(p, za, zb), numeric(n))
  b <- bank$F2; U <- cbind(ua, ub)[, b$side]
  out$F2 <- sweep((U > matrix(b$t, n, nrow(b), byrow = TRUE)) * 1, 2, b$sg, "*")
  b <- bank$F3
  ina <- ifelse(matrix(b$oa > 0, n, nrow(b), byrow = TRUE), outer(ua, 1 - b$qa, ">"), outer(ua, b$qa, "<"))
  inb <- ifelse(matrix(b$ob > 0, n, nrow(b), byrow = TRUE), outer(ub, 1 - b$qb, ">"), outer(ub, b$qb, "<"))
  out$F3 <- sweep((ina & inb) * 1, 2, b$sg, "*")
  b <- bank$F4
  out$F4 <- sweep(exp(-(outer(ua, b$ca, "-")^2 + outer(ub, b$cb, "-")^2) / matrix(2 * b$s^2, n, nrow(b), byrow = TRUE)), 2, b$sg, "*")
  b <- bank$F5; V <- cbind(ua, ub, (ua + ub) / 2)[, b$v]
  out$F5 <- sin(2 * pi * sweep(V, 2, b$f, "*") + matrix(b$ph, n, nrow(b), byrow = TRUE))
  do.call(cbind, out)
}
