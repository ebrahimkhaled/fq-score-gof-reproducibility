# time_fq_nhanes.R -- time FQ alone (one null fit + score statistic, chi-square reference) on NHANES,
# the largest of the five studies (n = 4915, 132 df). Mean over 5 repetitions; written to fq_timing.csv.

HERE <- normalizePath(".")   # run every script from the archive root
OUT  <- file.path(HERE, "results", "real_data")
source(file.path(HERE, "code", "common", "p3_common.R"))
o <- readRDS(file.path(OUT, "nhanes.rds")); X <- o$X; y <- o$y; n <- nrow(X)

reps <- 5
t0 <- proc.time()[["elapsed"]]
for (rep in seq_len(reps)) {
  X1 <- cbind(1, X); f <- glm.fit(X1, y, family = binomial()); ph <- f$fitted.values; w <- ph * (1 - ph)
  nb <- which(apply(X, 2, function(v) length(unique(v)) > 2)); PR <- combn(ncol(X), 2)
  Fq <- cbind(X[, nb]^2, do.call(cbind, lapply(seq_len(ncol(PR)), function(q) X[, PR[1, q]] * X[, PR[2, q]])))
  Fq <- scale(Fq); Fq <- Fq[, colSums(is.finite(Fq)) == n]
  Mi <- solve(crossprod(X1 * w, X1)); sv <- eff_SV(Fq, y - ph, w, X1, Mi); ro <- rao_of(sv$S, sv$V)
}
sec <- (proc.time()[["elapsed"]] - t0) / reps
res <- data.frame(set = "nhanes", n = n, df = ro[["df"]], R = ro[["R"]], seconds_per_FQ = sec, repetitions = reps,
                  machine = paste(Sys.info()[["sysname"]], R.version$version.string))
print(res)
utils::write.csv(res, file.path(OUT, "fq_timing.csv"), row.names = FALSE)
