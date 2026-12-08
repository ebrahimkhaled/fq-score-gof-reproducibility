# p6_tests.R -- the pattern-level statistics of P6 (47_RA_PLAN.md sec. 2) and the RA min-p.
#
#   p6_groups(X)                    covariate-pattern index of the fitted design X (no intercept), as ebrahim.gof
#                                   groups them (rows of round(cbind(1, X), 10)); returns group id per row, J, sizes m
#   p6_farrington(g, y, ph, X1)     Farrington's (1996) modified Pearson statistic for the grouped binomial data,
#                                   standardized with its moments conditional on the fitted coefficients (Farrington
#                                   1996 sec. 6, binomial case; Kuss 2002 eq. 4):
#                                     X_F = sum_j [(y_j - m_j p_j)^2 - (1 - 2 p_j)(y_j - m_j p_j)] / (m_j p_j (1 - p_j))
#                                     E   = J - k + sum_j H_jj / m_j     (H = grouped hat matrix, k = ncol(X1))
#                                     Var = 2 (1 - k / J) sum_j (m_j - 1) / m_j
#                                   Z = (X_F - E) / sqrt(Var); upper one-sided normal p. Var = 0 (every m_j = 1, where
#                                   X_F = J) gives Z = NA and p = 1: the test never rejects, as Kuss reports.
#   p6_mccullagh(g, y, ph, X1)      ebrahim.gof's gof_mccullagh_grouped() statistic computed from a precomputed
#                                   grouping (same formula; checked equal on every smoke-test data set)
#   p6_ra_minp(T1, T2)              47 sec. 2 item 3: per column p_k(b) = #{b' : T_k(b') >= T_k(b)} / (B + 1) over the
#                                   B + 1 fits (observed first), q = min_k p_k, p = (1 + #{b >= 1 : q_b <= q_0}) / (B + 1);
#                                   a failed fit is +Inf in both columns (P5's convention)
#   p6_share(g)                     r = share of observations whose pattern is shared with at least one other

p6_groups <- function(X) {
  X1 <- cbind(1, as.matrix(X))
  key <- apply(round(X1, 10), 1L, paste, collapse = "\r")
  id <- match(key, unique(key))
  list(id = id, J = max(id), m = tabulate(id), first = !duplicated(id), X1u = X1[!duplicated(id), , drop = FALSE])
}

p6_share <- function(g) sum(g$m[g$m >= 2]) / sum(g$m)

p6_grouped <- function(g, y, ph) {
  yg <- tabulate(g$id[y == 1], nbins = g$J)
  Pg <- ph[g$first]                                         # fitted risk is constant within a pattern
  list(yg = yg, Pg = Pg)
}

p6_farrington <- function(g, y, ph) {
  gr <- p6_grouped(g, y, ph); m <- g$m; P <- gr$Pg; k <- ncol(g$X1u); J <- g$J
  V <- m * P * (1 - P); r <- gr$yg - m * P
  XF <- sum((r^2 - (1 - 2 * P) * r) / V)
  vr <- 2 * (1 - k / J) * sum((m - 1) / m)
  if (!is.finite(vr) || vr <= 0) return(c(XF = XF, Z = NA_real_, p = 1))
  inv <- tryCatch(solve(crossprod(g$X1u, V * g$X1u)), error = function(e) NULL)
  if (is.null(inv)) return(c(XF = XF, Z = NA_real_, p = NA_real_))
  H <- V * rowSums((g$X1u %*% inv) * g$X1u)
  E <- J - k + sum(H / m)
  Z <- (XF - E) / sqrt(vr)
  c(XF = XF, Z = Z, p = stats::pnorm(Z, lower.tail = FALSE))
}

p6_mccullagh <- function(g, y, ph) {
  gr <- p6_grouped(g, y, ph); m <- g$m; P <- gr$Pg; Xu <- g$X1u; J <- g$J; k <- ncol(Xu)
  V <- m * P * (1 - P)
  X2 <- sum((gr$yg - m * P)^2 / V)
  k4 <- m * P * (1 - P) * (1 - 6 * P * (1 - P))
  mo <- ebrahim.gof:::.gof_mccullagh_moments(Xu, P, V, k4)
  if (is.null(mo)) return(NA_real_)
  E <- (J - k) - mo$Esub
  Var <- 2 * sum((m - 1) / m) + (1 - k / sum(m)) * mo$RSSu
  if (!is.finite(Var) || Var <= 0) return(NA_real_)
  (X2 - E) / sqrt(Var)
}

p6_ra_minp <- function(T1, T2) {
  Tm <- cbind(T1, T2); Tm[is.na(Tm)] <- Inf; B1 <- nrow(Tm)
  pm <- apply(Tm, 2, function(v) vapply(v, function(t) sum(v >= t), 0) / B1)
  q <- apply(matrix(pm, B1), 1, min)
  (1 + sum(q[-1] <= q[1])) / B1
}
