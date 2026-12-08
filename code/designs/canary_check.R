# Checks for the third benchmark (canary_design.R). Small simulations only; no new test is run.
#   1. coefficients against the Hosmer (1997) anchors they come from
#   2. null Hosmer-Lemeshow (deciles of risk, G = 10, chi2(8)) mean, sd and 5% rejection, 2,000 data sets,
#      against Canary et al. Tables 4 and 5a
#   3. Hosmer-Lemeshow power, 1,000 data sets, against Table 6a
# Writes canary_cells.csv, canary_fingerprints.csv, canary_check_out.txt (this folder).
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
source(file.path(here, "canary_design.R"))
sink(file.path(here, "canary_check_out.txt"), split = TRUE)
cat("canary_check.R run", format(Sys.time()), "|", R.version.string, "\n\n")

# ---------------------------------------------------------------------------
cat("== 1. Coefficients against the Hosmer (1997) anchors ==\n")
quad_coef <- function(J) solve(rbind(c(1, -1.5, 2.25), c(1, 3, 9), c(1, -3, 9)), qlogis(c(.05, .95, J)))
inter_coef <- function(I) solve(rbind(c(1, -3, 0, 0), c(1, -3, 1, -3), c(1, 3, 0, 0), c(1, 3, 1, 3)), qlogis(c(.1, .1, .2, .2 + I)))
cmp <- list(list("C4 vs H97 quadratic J = .05", CANARY_BETA$C4, quad_coef(.05)),
            list("C5 vs H97 quadratic J = .40", CANARY_BETA$C5, quad_coef(.40)),
            list("C7 vs H97 interaction I = .1", CANARY_BETA$C7, inter_coef(.1)),
            list("C8 vs H97 interaction I = .5", CANARY_BETA$C8, inter_coef(.5)),
            list("C6 vs (0, .8/3, .8/3, .65/3) (H97 N9 with beta0 = 0)", CANARY_BETA$C6, c(0, .8/3, .8/3, .65/3)))
for (r in cmp) {
  d <- r[[2]] - r[[3]]; bad <- which(abs(d) > 6e-4)
  cat(sprintf("%-55s printed (%s) anchors (%s) -> %s\n", r[[1]], paste(r[[2]], collapse = ", "),
              paste(sprintf("%.4f", r[[3]]), collapse = ", "),
              if (length(bad)) paste0("MISMATCH at position ", paste(bad, collapse = ","), " (diff ", paste(sprintf("%.4f", d[bad]), collapse = ","), ")") else "match"))
}
cat("C16 cloglog a2: the PDF's Table 2b prints -0.037 (the library digest dropped the minus sign).\n\n")

# ---------------------------------------------------------------------------
hl_dor <- function(y, p, G = 10) {
  br <- unique(quantile(p, seq(0, 1, length.out = G + 1)))
  g <- cut(p, br, include.lowest = TRUE)
  O <- tapply(y, g, sum); E <- tapply(p, g, sum); m <- tapply(p, g, length)
  stat <- sum((O - E)^2 / (E * (1 - E / m)))
  c(stat = stat, df = nlevels(g) - 2)
}
run_hl <- function(cell, n, R, seed0) {
  out <- matrix(NA, R, 2)
  for (r in seq_len(R)) {
    d <- make_canary(cell, n, seed0 + r)
    dat <- cbind(d$x, y = d$y)
    f <- suppressWarnings(glm(d$fit_formula, family = binomial(), data = dat))
    if (!f$converged) next
    out[r, ] <- hl_dor(d$y, fitted(f))
  }
  ok <- is.finite(out[, 1])
  c(mean = mean(out[ok, 1]), sd = sd(out[ok, 1]), rej = 100 * mean(out[ok, 1] > qchisq(.95, out[ok, 2])), used = sum(ok))
}

cat("== 2. Null Hosmer-Lemeshow (DOR, G = 10), 2,000 data sets per row ==\n")
cat("Published: Table 4 (mean, sd; r = 10,000, setting 6 r = 100,000) and Table 5a (% rejected at the 95th percentile).\n")
pubN <- read.table(header = TRUE, text = "
cell n mean sd rej
C1_null 500 8.0 3.9 4.8
C2_null 500 7.9 4.0 4.9
C3_null 500 7.4 3.8 3.5
C6_null 500 8.0 3.9 4.7
C7_null 100 7.2 3.4 2.2
C7_null 500 7.2 3.7 3.1
C8_null 100 7.1 3.4 2.4
C8_null 500 6.9 3.6 2.7
C9_null 100 8.0 3.7 3.8
C9_null 500 7.9 3.9 4.4
C10_null 100 8.1 3.8 4.3
C10_null 500 8.0 3.9 4.8
C11_null 500 7.9 3.9 4.8
C12_null 100 7.44 3.56 2.8
C12_null 500 7.33 3.65 3.0")
resN <- t(vapply(seq_len(nrow(pubN)), function(i) run_hl(pubN$cell[i], pubN$n[i], 2000L, 2400000L + 10000L * i), numeric(4)))
tabN <- cbind(pubN, sim_mean = round(resN[, "mean"], 2), sim_sd = round(resN[, "sd"], 2), sim_rej = round(resN[, "rej"], 1), used = resN[, "used"])
print(tabN, row.names = FALSE)
cat("Monte Carlo SE of a 5% rate with 2,000 data sets: about 0.5 points.\n\n")

cat("== 3. Hosmer-Lemeshow power (DOR, G = 10), 1,000 data sets per row ==\n")
pubP <- read.table(header = TRUE, text = "
cell n rej
C4_pow 100 32.0
C4_pow 500 80.0
C6_pow 100 4.4
C6_pow 500 4.9
C8_pow 100 9.9
C8_pow 500 38.7
C9_pow 100 32.5
C9_pow 500 99.7
C10_pow 100 6.4
C10_pow 500 11.6
C12_pow 100 5.8
C12_pow 500 7.7")
resP <- t(vapply(seq_len(nrow(pubP)), function(i) run_hl(pubP$cell[i], pubP$n[i], 1000L, 2600000L + 10000L * i), numeric(4)))
print(cbind(pubP, sim_rej = round(resP[, "rej"], 1), used = resP[, "used"]), row.names = FALSE)
cat("Table 6a prints 80.0 for setting 8 at n = 500 in the 'user' row but 38.7 in the 'cluster' row and in the summary block (0.3869);\n",
    "the deciles-of-risk columns must be equal across partition rows, so 38.7 is used.\n\n")

# ---------------------------------------------------------------------------
cells <- canary_cells()
write.csv(cells, file.path(here, "canary_cells.csv"), row.names = FALSE)
fp <- do.call(rbind, lapply(seq_len(nrow(cells)), function(k) do.call(rbind, lapply(c(100L, 500L), function(n) {
  seed <- 2300000L + 1000L * k + 1L; d <- make_canary(cells$cell_id[k], n, seed)
  data.frame(cell_id = cells$cell_id[k], n = n, seed = seed, sum_y = sum(d$y),
             sum_x = sprintf("%.10f", sum(as.matrix(d$x))), rng = "L'Ecuyer-CMRG")
}))))
write.csv(fp, file.path(here, "canary_fingerprints.csv"), row.names = FALSE)
a <- make_canary("C12_pow", 100, 7); b <- make_canary("C12_pow", 100, 7)
stopifnot(identical(a$y, b$y), identical(a$x, b$x))
cat("Wrote canary_cells.csv (", nrow(cells), "cells) and canary_fingerprints.csv; reproducibility check passed.\n")
sink()
