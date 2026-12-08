# real_data_refit.R -- post hoc step (labelled post hoc in the paper): refit burn1000 with the two terms FQ flags
# (tbsa^2 and age x inh_inj) and test the remaining FQ directions. No bootstrap: n / df >= 5 throughout.

HERE <- normalizePath(".")   # run every script from the archive root
OUT  <- file.path(HERE, "results", "real_data")
suppressMessages({ library(ebrahim.gof) })
source(file.path(HERE, "code", "common", "p3_common.R"))
o <- readRDS(file.path(OUT, "burn1000.rds")); X <- o$X; y <- o$y; n <- nrow(X)

fq_basis <- function(X) {                                    # as real_data.R
  pb <- ncol(X); nm <- colnames(X); nb <- which(apply(X, 2, function(v) length(unique(v)) > 2))
  Fq <- X[, nb, drop = FALSE]^2; lab <- paste0(nm[nb], "^2"); PR <- utils::combn(pb, 2)
  Fq <- cbind(Fq, do.call(cbind, lapply(seq_len(ncol(PR)), function(q) X[, PR[1, q]] * X[, PR[2, q]])))
  lab <- c(lab, paste0(nm[PR[1, ]], " x ", nm[PR[2, ]])); Fq <- scale(Fq); keep <- colSums(is.finite(Fq)) == n
  Fq <- Fq[, keep, drop = FALSE]; colnames(Fq) <- lab[keep]; Fq
}
fq_test <- function(Xmodel, Fq) {
  X1 <- cbind(1, Xmodel); f <- suppressWarnings(stats::glm.fit(X1, y, family = stats::binomial()))
  ph <- f$fitted.values; w <- ph * (1 - ph); Mi <- solve(crossprod(X1 * w, X1))
  sv <- eff_SV(Fq, y - ph, w, X1, Mi); ro <- rao_of(sv$S, sv$V)
  z <- sv$S / sqrt(pmax(diag(sv$V), 1e-12))
  list(R = ro[["R"]], df = ro[["df"]], p = stats::pchisq(ro[["R"]], ro[["df"]], lower.tail = FALSE), dev = f$deviance,
       top = head(z[order(-abs(z))], 3), fit = f)
}
hl_p <- function(Xmodel) {
  dd <- as.data.frame(Xmodel); names(dd) <- paste0("v", seq_len(ncol(dd))); dd$y <- y
  g <- suppressWarnings(stats::glm(y ~ ., data = dd, family = stats::binomial()))
  as.numeric(ebrahim.gof:::gof_hl(ebrahim.gof:::.gof_context(g, NULL, NULL, G = 10L))$p_value)
}
auc <- function(ph) { r <- rank(ph); n1 <- sum(y); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * (length(y) - n1)) }

Fq <- fq_basis(X)
add <- c("tbsa^2", "age x inh_inj")
Xa <- cbind(X, Fq[, add])
m0 <- fq_test(X, Fq)
m1 <- fq_test(Xa, Fq[, setdiff(colnames(Fq), add), drop = FALSE])
lr <- m0$dev - m1$dev
res <- data.frame(model = c("main effects", "main effects + tbsa^2 + age x inh_inj"),
                  FQ_R = c(m0$R, m1$R), FQ_df = c(m0$df, m1$df), FQ_p = c(m0$p, m1$p),
                  HL_p = c(hl_p(X), hl_p(Xa)), deviance = c(m0$dev, m1$dev),
                  AIC = c(m0$dev + 2 * (ncol(X) + 1), m1$dev + 2 * (ncol(Xa) + 1)),
                  AUC = c(auc(m0$fit$fitted.values), auc(m1$fit$fitted.values)))
print(res, digits = 4)
cat(sprintf("LR test of the two added terms: %.2f on 2 df, p = %.3g\n", lr, stats::pchisq(lr, 2, lower.tail = FALSE)))
cat("largest components (signed) remaining after refit:\n"); print(m1$top)
cf <- m1$fit$coefficients; names(cf) <- c("(Intercept)", colnames(Xa)); print(round(cf, 3))
utils::write.csv(res, file.path(OUT, "burn1000_refit.csv"), row.names = FALSE)
# the added columns are squares / products of standardized covariates, rescaled to SD 1,
# so their coefficients are per standard deviation of the added term
utils::write.csv(data.frame(term = names(cf), coefficient = unname(cf)),
                 file.path(OUT, "burn1000_refit_coefficients.csv"), row.names = FALSE)
utils::write.csv(data.frame(term = names(m1$top), component = unname(m1$top)),
                 file.path(OUT, "burn1000_refit_top_components.csv"), row.names = FALSE)
