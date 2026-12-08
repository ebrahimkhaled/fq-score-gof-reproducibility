# All standardized FQ components t_k for the burn and NHANES studies, read from the stored
# real-data results (results/real_data/<set>.rds, written by real_data.R). Used by Figure 2.
# Run from the archive root:  Rscript code/real_data/components_all.R

out <- do.call(rbind, lapply(c("burn1000", "nhanes"), function(s) {
  r <- readRDS(file.path("results", "real_data", paste0(s, ".rds")))
  r$comps
}))
write.csv(out, file.path("results", "real_data", "components_all.csv"), row.names = FALSE)
print(table(out$set))
print(head(out[out$set == "burn1000", ], 5))
