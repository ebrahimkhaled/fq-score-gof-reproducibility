# p7_stats_check.R -- recompute FQ-999 and RA-FQ-999 from the stored float64 R (and Farrington Z) in results/p8/stats
# and compare with the row files; count statistics entries without a row and rows without statistics.
# Usage: Rscript p7_stats_check.R <main|time> <liu|K>
args <- commandArgs(TRUE); MODE <- args[1]; PART <- args[2]
HERE <- normalizePath(".")   # run every script from the archive root
source(file.path(HERE, "code", "common", "dg21_arms.R")); source(file.path(HERE, "code", "common", "p6_tests.R"))
ROWD <- file.path(HERE, "results", "p8", if (MODE == "time") "rows_time" else "rows")
STATD <- if (MODE == "time") file.path(HERE, "results", "p8", "stats", "time") else file.path(HERE, "results", "p8", "stats")
pf <- if (PART == "liu") c("p_FQ999", "p_RAFQ999") else c("p_fq999", "p_rafq999")
nrow_ok <- 0L; nostat <- 0L; orphans <- 0L; maxd <- 0; nlen <- 0L
for (f in list.files(ROWD, pattern = paste0("^", PART, "_.*csv$"), full.names = TRUE)) {
  R <- utils::read.csv(f); sf <- file.path(STATD, sub("csv$", "rds", basename(f)))
  st <- if (file.exists(sf)) readRDS(sf) else list()
  orphans <- orphans + sum(!(as.integer(names(st)) %in% R$rep))
  for (i in seq_len(nrow(R))) {
    r <- R[i, ]; if (r$fail == 1) next
    s <- st[[as.character(r$rep)]]; if (is.null(s)) { nostat <- nostat + 1L; next }
    stopifnot(typeof(s$R) == "double"); if (length(s$R) != 1000L) nlen <- nlen + 1L
    p999 <- dg21_boot_p(s$R); pra <- if (r$ra_on == 1) p6_ra_minp(s$R, s$TF) else p999
    maxd <- max(maxd, abs(c(p999, pra) - as.numeric(r[pf]))); nrow_ok <- nrow_ok + 1L
  }
}
cat(sprintf("%s %s: %d rows checked; rows without statistics %d; R vectors not of length 1000: %d; max |recomputed - row| = %.2g; statistics entries without a row: %d\n",
            MODE, PART, nrow_ok, nostat, nlen, maxd, orphans))
