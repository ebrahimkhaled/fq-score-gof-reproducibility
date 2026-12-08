# POST HOC: FQ with the asymptotic chi2(df) reference on the P4 data sets (Canary, plasmode), from stored statistics.
R0 <- file.path(normalizePath("."), "results")   # run from the archive root
OUT <- file.path(R0, "p4")
one <- function(f) {
  sf <- file.path(R0, "p4", "stats", sub("csv$", "rds", basename(f))); if (!file.exists(sf)) return(NULL)
  R <- utils::read.csv(f); st <- readRDS(sf)
  do.call(rbind, lapply(seq_len(nrow(R)), function(i) {
    s <- st[[as.character(R$rep[i])]]; if (is.null(s)) return(NULL)
    S <- matrix(readBin(s$f32, "double", n = length(s$f32) / 4, size = 4), nrow = s$nrow, dimnames = list(NULL, s$cols))
    t1 <- S[1, "FQ"]; df <- R$fq_df[i]
    data.frame(file = basename(f), rep = R$rep[i], T = t1, df = df,
               p_fqchi2 = if (is.finite(t1) && isTRUE(df > 0)) stats::pchisq(t1, df, lower.tail = FALSE) else NA_real_)
  }))
}
cl <- parallel::makeCluster(12)
res <- do.call(rbind, parallel::parLapplyLB(cl, list.files(file.path(R0, "p4", "rows"), "csv$", full.names = TRUE), one, chunk.size = 1L))
parallel::stopCluster(cl)
utils::write.csv(res, file.path(OUT, "chi2_p4.csv"), row.names = FALSE)
cat("rows", nrow(res), "NA", sum(is.na(res$p_fqchi2)), "\n")
