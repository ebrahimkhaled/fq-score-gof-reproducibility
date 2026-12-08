# plasmode_build.R -- build results/plasmode/truth.rds once (31_PLASMODE_BENCHMARK_SPEC.md sec. 1-2) and list the
# eligible (set, n) combinations. One core; no outcome is simulated here.
HERE <- normalizePath(".")   # run every script from the archive root
source(file.path(HERE, "code", "designs", "plasmode_design.R"))
dir.create(file.path(HERE, "results", "plasmode"), showWarnings = FALSE, recursive = TRUE)
T <- build_plasmode_truth(file.path(HERE, "code", "common"), file.path(HERE, "results", "plasmode", "truth.rds"))
tab <- do.call(rbind, lapply(T, function(t) data.frame(s = t$s, set = t$set, stratum = t$stratum, N = t$N, n = t$n, k = length(t$cols),
  n_cont = sum(t$type == "cont"), n_ord = sum(t$type == "ord"), n_bin = sum(t$type == "bin"))))
print(tab, row.names = FALSE)
cat(sprintf("eligible combinations: %d (n = 50: %d, n = 100: %d, n = 500: %d)\n", nrow(tab), sum(tab$n == 50), sum(tab$n == 100), sum(tab$n == 500)))
utils::write.csv(tab, file.path(HERE, "results", "plasmode", "eligible.csv"), row.names = FALSE)
