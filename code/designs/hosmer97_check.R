# Checks for the second benchmark (hosmer97_design.R). Small: no test is run.
#   1. coefficients solved from the anchors reproduce the anchors to 1e-8
#   2. coefficients compared with those printed in Liu et al. (2024) and Canary et al. (2015)
#   3. the complementary log-log sign question, settled from the Stukel link formula
#   4. 2,000 null data sets at n = 100 for three null cells: fitted-probability quantiles
#      against Hosmer et al. (1997) Table III
# Writes: hosmer97_cells.csv, hosmer97_fingerprints.csv, hosmer97_check_out.txt (same dir).
#
# Run: Rscript hosmer97_check.R   (from this folder)

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
source(file.path(here, "hosmer97_design.R"))
out_txt <- file.path(here, "hosmer97_check_out.txt")
sink(out_txt, split = TRUE)
cat("hosmer97_check.R run", format(Sys.time()), "| R", R.version.string, "\n\n")

# ---------------------------------------------------------------------------
cat("== 1. Anchors reproduced ==\n")
worst <- 0
for (J in HOSMER97_J) {
  b <- quad_coef(J)
  got <- plogis(b[["b0"]] + b[["b1"]] * c(-1.5, 3, -3) + b[["b2"]] * c(-1.5, 3, -3)^2)
  err <- max(abs(got - c(0.05, 0.95, J)))
  worst <- max(worst, err)
  cat(sprintf("Q  J=%.2f  b = (%.4f, %.4f, %.4f)  max anchor error %.1e\n",
              J, b[1], b[2], b[3], err))
}
for (I in HOSMER97_I) {
  b <- inter_coef(I)
  xs <- c(-3, -3, 3, 3); ds <- c(0, 1, 0, 1)
  got <- plogis(b[["b0"]] + b[["b1"]] * xs + b[["b2"]] * ds + b[["b3"]] * xs * ds)
  err <- max(abs(got - c(0.1, 0.1, 0.2, 0.2 + I)))
  worst <- max(worst, err)
  cat(sprintf("I  I=%.1f   b = (%.4f, %.4f, %.4f, %.4f)  max anchor error %.1e\n",
              I, b[1], b[2], b[3], b[4], err))
}
stopifnot(worst < 1e-8)
cat(sprintf("PASS: worst anchor error %.1e < 1e-8\n", worst))
lin <- c(qlogis(0.05), qlogis(0.95))
b1lin <- diff(lin) / 4.5; b0lin <- lin[1] + 1.5 * b1lin
cat(sprintf("Linear model through pi(-1.5)=.05, pi(3)=.95 gives pi(-3) = %.4f (HH02 p. 2730 says 0.007)\n\n",
            plogis(b0lin - 3 * b1lin)))

# ---------------------------------------------------------------------------
cat("== 2. Against printed coefficients (3-decimal rounding: tolerance 6e-4) ==\n")
cat("Canary (2015) values are from the library digest, which drops minus signs; compared in absolute value.\n")
printed <- list(
  list(src = "Liu et al. 2024, Setting 1 (b0, b1)",          ours = quad_coef(0.05)[1:2], pr = c(-1.963, 0.982), abs = FALSE),
  list(src = "Canary et al. 2015, setting 4 (W=.05)",          ours = quad_coef(0.05),      pr = c(1.963, 0.982, 0.218), abs = TRUE),
  list(src = "Canary et al. 2015, setting 5 (W=.4)",           ours = quad_coef(0.40),      pr = c(3.232, 0.558, 0.500), abs = TRUE),
  list(src = "Canary et al. 2015, setting 8 (stronger inter.)", ours = inter_coef(0.5),     pr = c(1.792, 0.135, 1.117, 0.372), abs = TRUE),
  list(src = "Canary et al. 2015, setting 7 (weaker inter.)",  ours = inter_coef(0.1),      pr = c(1.792, 0.135, 0.027, 0.090), abs = TRUE),
  list(src = "Liu et al. 2024, Setting 3 (b0, b1, b2)",         ours = inter_coef(0.5)[1:3], pr = c(-1.972, 0.135, 1.117), abs = FALSE)
)
for (r in printed) {
  o <- if (r$abs) abs(r$ours) else r$ours
  dif <- o - r$pr
  bad <- which(abs(dif) > 6e-4)
  cat(sprintf("%-48s ours (%s) printed (%s) -> %s\n", r$src,
              paste(sprintf("%.4f", r$ours), collapse = ", "),
              paste(sprintf("%.3f", r$pr), collapse = ", "),
              if (length(bad)) paste0("MISMATCH in position ", paste(bad, collapse = ","),
                                      " (diff ", paste(sprintf("%.4f", dif[bad]), collapse = ","), ")")
              else "match"))
}
cat("\n")

# ---------------------------------------------------------------------------
cat("== 3. Complementary log-log: sign of a2 ==\n")
# Stukel's claim: with suitable location and scale, plogis(h_a(c0 + c1 t)) approximates
# the target link F(t). For each target, choose (c0, c1) and, when free, (a1, a2) to
# minimise the squared probability error over t where F(t) is in [.001, .999].
fit_stukel <- function(Ft, t, a_fixed = NULL, crit = "rms_prob") {
  loss <- function(par) {
    if (is.null(a_fixed)) { a1 <- par[3]; a2 <- par[4] } else { a1 <- a_fixed[1]; a2 <- a_fixed[2] }
    p <- plogis(stukel_h(par[1] + par[2] * t, a1, a2))
    switch(crit,
      rms_prob  = mean((p - Ft)^2),
      max_prob  = max(abs(p - Ft)),
      rms_logit = mean((qlogis(pmin(pmax(p, 1e-12), 1 - 1e-12)) - qlogis(Ft))^2))
  }
  start <- if (is.null(a_fixed)) c(0, 1, 0.1, 0.1) else c(0, 1)
  best <- NULL
  for (s1 in c(0.6, 1, 1.6)) for (s0 in c(-0.5, 0, 0.5)) {
    st <- start; st[1] <- s0; st[2] <- s1
    o <- optim(st, loss, method = "Nelder-Mead", control = list(maxit = 20000, reltol = 1e-14))
    if (is.null(best) || o$value < best$value) best <- o
  }
  best
}
t_cl <- seq(log(-log(1 - 0.001)), log(-log(1 - 0.999)), length.out = 2001)
F_cl <- 1 - exp(-exp(t_cl))
t_pr <- seq(qnorm(0.001), qnorm(0.999), length.out = 2001)
F_pr <- pnorm(t_pr)

free_pr <- fit_stukel(F_pr, t_pr)
cat(sprintf("Sanity, probit target, (a1, a2) free: a1 = %.3f, a2 = %.3f (Stukel: .165, .165); rms %.2e\n",
            free_pr$par[3], free_pr$par[4], sqrt(free_pr$value)))
free_cl <- fit_stukel(F_cl, t_cl)
cat(sprintf("cloglog target, (a1, a2) free:       a1 = %.3f, a2 = %.3f; rms %.2e\n",
            free_cl$par[3], free_cl$par[4], sqrt(free_cl$value)))
neg <- fit_stukel(F_cl, t_cl, c(0.62, -0.037))
pos <- fit_stukel(F_cl, t_cl, c(0.62,  0.037))
zer <- fit_stukel(F_cl, t_cl, c(0.62,  0.000))
cat(sprintf("cloglog target, a = (.62, -.037): rms %.3e\n", sqrt(neg$value)))
cat(sprintf("cloglog target, a = (.62,  0   ): rms %.3e\n", sqrt(zer$value)))
cat(sprintf("cloglog target, a = (.62, +.037): rms %.3e\n", sqrt(pos$value)))
cat("Note: the free probit fit depends on the criterion, so it need not return Stukel's .165 exactly;\n",
    "the question here is only the SIGN of a2, which is checked under three criteria:\n")
for (cr in c("rms_prob", "max_prob", "rms_logit")) {
  vn <- fit_stukel(F_cl, t_cl, c(0.62, -0.037), cr)$value
  vp <- fit_stukel(F_cl, t_cl, c(0.62,  0.037), cr)$value
  fr <- fit_stukel(F_cl, t_cl, NULL, cr)$par
  cat(sprintf("  %-9s  loss(-.037) = %.3e  loss(+.037) = %.3e  -> %s better; free fit a2 = %.3f\n",
              cr, vn, vp, if (vn < vp) "-.037" else "+.037", fr[4]))
}
cat("Reasoning: a1 shapes the upper tail (eta >= 0) and a2 the lower tail. The cloglog upper tail\n",
    "is short (1 - F = exp(-e^t)), hence a1 > 0. Its lower tail F ~ e^t is exponential like the\n",
    "logistic, so a2 is near 0; its sign is whichever value fits better above.\n")
verdict <- if (neg$value < pos$value) "-0.037 (as in Hosmer et al. 1997 Table V and Stukel 1988)" else "+0.037 (as printed in Hosmer and Hjort 2002 and Canary et al. 2015)"
cat("VERDICT: the better-fitting sign is", verdict, "\n")
gap <- max(abs(plogis(stukel_h(0.8 * seq(-3, 3, 0.01), 0.62, -0.037)) -
               plogis(stukel_h(0.8 * seq(-3, 3, 0.01), 0.62,  0.037))))
cat(sprintf("On the design (eta = 0.8x, x in [-3,3]) the two signs differ by at most %.4f in probability.\n\n", gap))

# ---------------------------------------------------------------------------
cat("== 4. Null cells, n = 100, 2,000 data sets: mean of sample quantiles of the true pi ==\n")
cat("Published (H97 Table III, expected values for n = 100): pi(1), Q1, Q2, Q3, pi(n)\n")
pub <- list(N1_U6   = c(0.009, 0.087, 0.500, 0.913, 0.991),
            N5_N1.5 = c(0.057, 0.304, 0.500, 0.696, 0.943),
            N6_chi4 = c(0.009, 0.025, 0.062, 0.202, 0.965))
for (cl in names(pub)) {
  qs <- t(vapply(seq_len(2000), function(r) {
    d <- make_hosmer97(cl, 100, 2200000 + r)
    p <- d$truth$p
    c(min(p), quantile(p, c(.25, .5, .75), names = FALSE), max(p), mean(d$y))
  }, numeric(6)))
  m <- colMeans(qs)
  cat(sprintf("%-8s simulated %s | published %s | mean event rate %.3f\n", cl,
              paste(sprintf("%.3f", m[1:5]), collapse = " "),
              paste(sprintf("%.3f", pub[[cl]]), collapse = " "), m[6]))
}
cat(sprintf("Population quartiles for reference: U(-6,6) Q1 = plogis(-2.4) = %.3f (HH02 Table II prints .083);\n",
            plogis(-2.4)))
cat(sprintf("  N(0, sd 1.5) Q1 = %.3f; chi2(4) median = %.3f. Differences of <= .007 from Table III are\n",
            plogis(0.8 * qnorm(.25, 0, 1.5)), plogis(-4.9 + 0.65 * qchisq(.5, 4))))
cat("  of the size expected from the sample-quantile definition (not stated in the papers).\n")
# the sd-versus-variance reading of N(0, 1.5)
RNGkind("L'Ecuyer-CMRG"); set.seed(2300000)
pv <- plogis(0.8 * rnorm(2e5, 0, sqrt(1.5)))
cat(sprintf("If 1.5 were the VARIANCE, Q1 of pi would be %.3f (published .304), so 1.5 is the sd.\n\n",
            quantile(pv, .25)))

# ---------------------------------------------------------------------------
cells <- hosmer97_cells()
write.csv(cells, file.path(here, "hosmer97_cells.csv"), row.names = FALSE)
cat("Wrote hosmer97_cells.csv with", nrow(cells), "cells\n")

# Fingerprints: first data set of every cell at n = 100 and 500.
# Seed rule: 2100000 + 1000 * (row of the cell in hosmer97_cells.csv) + rep, rep = 1.
fp <- do.call(rbind, lapply(seq_len(nrow(cells)), function(k) {
  do.call(rbind, lapply(c(100L, 500L), function(n) {
    seed <- 2100000L + 1000L * k + 1L
    d <- make_hosmer97(cells$cell_id[k], n, seed)
    data.frame(cell_id = cells$cell_id[k], n = n, seed = seed,
               sum_y = sum(d$y), sum_x = sprintf("%.10f", sum(as.matrix(d$x))),
               rng = "L'Ecuyer-CMRG", stringsAsFactors = FALSE)
  }))
}))
write.csv(fp, file.path(here, "hosmer97_fingerprints.csv"), row.names = FALSE)
cat("Wrote hosmer97_fingerprints.csv with", nrow(fp), "rows\n")

# reproducibility: the same call twice gives the same data
a <- make_hosmer97("Q_J0.10", 100, 7); b <- make_hosmer97("Q_J0.10", 100, 7)
stopifnot(identical(a$y, b$y), identical(a$x, b$x))
# every fitted formula is fittable on its data set
for (k in seq_len(nrow(cells))) {
  d <- make_hosmer97(cells$cell_id[k], 500, 2400000 + k)
  f <- suppressWarnings(glm(d$fit_formula, family = binomial(), data = cbind(d$x, y = d$y)))
  stopifnot(all(is.finite(coef(f))))
}
cat("PASS: reproducible, and every fitted formula fits at n = 500\n")
sink()
