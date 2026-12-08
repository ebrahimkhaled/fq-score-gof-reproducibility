# robust_k.R -- post hoc (seen data; report only): on the stored P8 Kuss statistics, replace the min-p in RA-FQ-n's ON branch
# by (a) a bootstrap-calibrated Cauchy combination, (b) Bonferroni 2 * min(p_FQ999, p_Z999), (c) Farrington Z alone (p_Z999).
# Writes one row per Kuss data set to results/p8/posthoc/robust_k.csv. No simulation is run.
HERE <- normalizePath(".")   # run every script from the archive root
ROWD <- file.path(HERE, "results", "p8", "rows"); STATD <- file.path(HERE, "results", "p8", "stats")
boot_p <- function(T) { T[!is.finite(T) | is.na(T)] <- Inf; (1 + sum(T[-1] >= T[1])) / length(T) }
colp <- function(v) { v[is.na(v)] <- Inf; B1 <- length(v); (B1 - rank(v, ties.method = "min") + 1) / B1 }
minp <- function(T1, T2) { q <- pmin(colp(T1), colp(T2)); (1 + sum(q[-1] <= q[1])) / length(q) }
cauchy <- function(T1, T2) {
  P <- cbind(colp(T1), colp(T2)); C <- rowMeans(tan((0.5 - P) * pi))
  (1 + sum(C[-1] >= C[1])) / length(C)
}
out <- list(); k <- 0L
for (f in list.files(ROWD, pattern = "^K_.*csv$", full.names = TRUE)) {
  R <- utils::read.csv(f, colClasses = c(con = "character")); st <- readRDS(file.path(STATD, sub("csv$", "rds", basename(f))))
  for (i in seq_len(nrow(R))) {
    r <- R[i, ]; if (r$fail == 1) next
    s <- st[[as.character(r$rep)]]
    pz <- boot_p(s$TF); pf <- boot_p(s$R)
    k <- k + 1L
    out[[k]] <- data.frame(cell = r$cell, n = r$n, con = r$con, kind = r$kind, rep = r$rep, ra_on = r$ra_on,
                           p_minp_check = minp(s$R, s$TF), p_rafq999 = r$p_rafq999,
                           p_cauchy = cauchy(s$R, s$TF), p_bonf = min(1, 2 * min(pf, pz)), p_z999 = pz)
  }
}
D <- do.call(rbind, out)
cat(sprintf("rows %d; max |rank-based min-p - stored RA-FQ-999| on ON rows = %.2g\n", nrow(D),
            max(abs(D$p_minp_check - D$p_rafq999)[D$ra_on == 1])))
utils::write.csv(D, file.path(HERE, "results", "p8", "posthoc", "robust_k.csv"), row.names = FALSE)
