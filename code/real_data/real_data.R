# real_data.R -- Paper A real-data analysis (rules: "Real data selection rule.md", written before this ran).
# Five aplore3 sets, census preparation, the P8 test definitions, one bootstrap stream of 999 refits per set.
# Usage: Rscript real_data.R [set]      (no argument = all sets)

args <- commandArgs(TRUE)
ONLY <- if (length(args)) args[1] else NA
HERE <- normalizePath(".")   # run every script from the archive root
PAP  <- HERE   # earlier project folder; its two shared files are now in code/common
OUT  <- file.path(HERE, "results", "real_data"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

suppressMessages({ library(ebrahim.gof); library(statmod); library(aplore3); library(mlbench) })
source(file.path(HERE, "code", "common", "tier3_common.R"))      # keep_rng
source(file.path(HERE, "code", "common", "p3_common.R"))              # eff_SV, rao_of
source(file.path(HERE, "code", "common", "p6_tests.R"))               # p6_groups, p6_share, p6_farrington, p6_ra_minp

## census0.R's yes(), part_A() and prep(), evaluated without running the census script
take_fun <- function(file, name) {
  src <- readLines(file); a <- grep(paste0("^", name, " <- function"), src)
  b <- a - 1 + grep("^}", src[a:length(src)])[1]
  eval(parse(text = src[a:b]), envir = globalenv())
}
cs <- file.path(HERE, "code", "common", "census0.R")
eval(parse(text = grep("^yes <- function", readLines(cs), value = TRUE)), envir = globalenv())
take_fun(cs, "part_A"); take_fun(cs, "prep")
take_fun(file.path(HERE, "code", "common", "lecessie_algebraic.R"), "lc_fast")

dg21_boot_p <- function(T) { T[!is.finite(T) | is.na(T)] <- Inf; (1 + sum(T[-1] >= T[1])) / length(T) }
stukel_pub <- function(fit) {                                 # p8_kuss_run.R, verbatim
  ph <- as.numeric(stats::fitted(fit)); g <- stats::qlogis(ph)
  Z <- cbind(0.5 * g^2 * (ph >= 0.5), -0.5 * g^2 * (ph < 0.5))
  z <- suppressWarnings(as.numeric(statmod::glm.scoretest(fit, Z)))
  ok <- is.finite(z) & apply(Z, 2, function(v) any(v != 0)); z[!ok] <- NA
  fb <- if (all(ok)) 0L else if (any(ok)) 1L else 2L
  if (fb == 0L) stats::pchisq(sum(z^2), 2, lower.tail = FALSE) else if (fb == 1L) stats::pchisq(z[ok]^2, 1, lower.tail = FALSE) else NA
}

## FQ features: dg21_fixed()'s code, plus column names
fq_basis <- function(X) {
  n <- nrow(X); pb <- ncol(X); nm <- colnames(X)
  nb <- which(apply(X, 2, function(v) length(unique(v)) > 2))
  Fq <- NULL; lab <- character()
  if (length(nb)) { Fq <- X[, nb, drop = FALSE]^2; lab <- paste0(nm[nb], "^2") }
  if (pb >= 2) { PR <- utils::combn(pb, 2)
    Fq <- cbind(Fq, do.call(cbind, lapply(seq_len(ncol(PR)), function(q) X[, PR[1, q]] * X[, PR[2, q]])))
    lab <- c(lab, paste0(nm[PR[1, ]], " x ", nm[PR[2, ]])) }
  Fq <- scale(Fq); keep <- colSums(is.finite(Fq)) == n
  Fq <- Fq[, keep, drop = FALSE]; colnames(Fq) <- lab[keep]; Fq
}

POOL <- c("lowbwt", "icu", "chdage", "glow500", "myopia", "burn1000", "nhanes")
B <- 999L
sets <- Filter(function(s) s$name %in% POOL, part_A())
k <- 0L; rows <- list(); comps <- list()
for (s in sets) {
  pr <- prep(s)
  if (pr$reason != "") { cat(sprintf("%-9s excluded: %s\n", s$name, pr$reason)); next }
  k <- k + 1L
  if (!is.na(ONLY) && s$name != ONLY) next
  t0 <- proc.time()[["elapsed"]]
  X <- pr$Xs; y <- pr$y; n <- nrow(X); p <- ncol(X); X1 <- cbind(1, X)
  grp <- p6_groups(X); r <- p6_share(grp); on <- r >= 0.5
  Fq <- fq_basis(X)
  fit_once <- function(yy) tryCatch(suppressWarnings(stats::glm.fit(X1, yy, family = stats::binomial())), error = function(e) NULL)
  f0 <- fit_once(y)
  As <- ebrahim.gof:::.proj_weight(base::scale(X[, apply(X, 2, stats::sd) > 0, drop = FALSE]))
  RNGkind("L'Ecuyer-CMRG"); set.seed(20261207L + k)
  Rall <- TF <- TPS <- rep(Inf, B + 1L); dfs <- rep(NA_real_, B + 1L)
  for (b in 0:B) {
    if (b == 0L) { yb <- y; fb <- f0 } else { yb <- stats::rbinom(n, 1L, f0$fitted.values); fb <- fit_once(yb) }
    if (is.null(fb) || !all(is.finite(fb$coefficients))) next
    ph <- fb$fitted.values; w <- ph * (1 - ph)
    Mi <- tryCatch(solve(crossprod(X1 * w, X1)), error = function(e) NULL); if (is.null(Mi)) next
    res <- yb - ph
    sv <- eff_SV(Fq, res, w, X1, Mi); ro <- rao_of(sv$S, sv$V); Rall[b + 1L] <- ro[["R"]]; dfs[b + 1L] <- ro[["df"]]
    if (b == 0L) S0 <- sv
    TPS[b + 1L] <- ebrahim.gof:::.proj_stat(res, As)
    if (is.finite(Rall[b + 1L])) TF[b + 1L] <- p6_farrington(grp, yb, pmin(pmax(ph, 1e-6), 1 - 1e-6))[["Z"]]
  }
  df <- dfs[1]; R0 <- Rall[1]
  p_chi <- if (is.finite(R0) && isTRUE(df > 0)) stats::pchisq(R0, df, lower.tail = FALSE) else NA_real_
  p_boot <- dg21_boot_p(Rall)
  p_fq <- if (n / df >= 5 && !is.na(p_chi)) p_chi else p_boot
  p_fqr <- if (on) p6_ra_minp(Rall, TF) else p_fq
  dd <- as.data.frame(X); names(dd) <- paste0("v", seq_len(p)); dd$y <- y
  g0 <- suppressWarnings(stats::glm(y ~ ., data = dd, family = stats::binomial()))
  ctx <- keep_rng(tryCatch(suppressWarnings(ebrahim.gof:::.gof_context(g0, NULL, NULL, G = 10L)), error = function(e) NULL))
  pget <- function(f) tryCatch(as.numeric(f(ctx)$p_value), error = function(e) NA_real_)
  xf <- p6_farrington(grp, y, pmin(pmax(f0$fitted.values, 1e-6), 1 - 1e-6))
  row <- data.frame(set = s$name, k = k, n = n, p = p, events = sum(y), J = grp$J, r = r, fqr_branch = if (on) "ON" else "OFF",
                    fq_df = df, n_over_df = n / df, fq_R = R0,
                    p_FQ = p_fq, p_FQR = p_fqr, p_FQ_chi2 = p_chi, p_FQ_boot = p_boot,
                    p_PROJs = dg21_boot_p(TPS),
                    p_HL = pget(ebrahim.gof:::gof_hl),
                    p_leCessie = tryCatch(unname(lc_fast(y, f0$fitted.values, X1, lapply(seq_len(p), function(q) X[, q]))["p"]), error = function(e) NA_real_),
                    p_Stukel = tryCatch(stukel_pub(g0), error = function(e) NA_real_),
                    p_XF = xf[["p"]], XF_Z = xf[["Z"]],
                    p_McCullagh = pget(ebrahim.gof:::gof_mccullagh_grouped),
                    p_Osius = pget(ebrahim.gof:::gof_osius),
                    failed_refits = sum(!is.finite(Rall[-1])), seconds = proc.time()[["elapsed"]] - t0)
  z <- S0$S / sqrt(pmax(diag(S0$V), 1e-12))
  cz <- data.frame(set = s$name, term = colnames(Fq), z = z)[order(-abs(z)), ]
  comps[[s$name]] <- cz; rows[[s$name]] <- row
  saveRDS(list(row = row, R = Rall, TF = TF, TPS = TPS, comps = cz, X = X, y = y), file.path(OUT, paste0(s$name, ".rds")))
  cat(sprintf("%-9s n=%d p=%d r=%.3f %s df=%d | FQ %.4g FQ-R %.4g | PROJs %.4g HL %.4g lC %.4g Stukel %.4g XF %.4g | %.0f s\n",
              s$name, n, p, r, row$fqr_branch, df, p_fq, p_fqr, row$p_PROJs, row$p_HL, row$p_leCessie, row$p_Stukel, row$p_XF, row$seconds))
  flush.console()
}
if (length(rows)) {
  tab <- do.call(rbind, rows)
  f <- file.path(OUT, if (is.na(ONLY)) "real_data_results.csv" else paste0("real_data_", ONLY, ".csv"))
  utils::write.csv(tab, f, row.names = FALSE)
  utils::write.csv(do.call(rbind, lapply(comps, head, 3)), file.path(OUT, sub("results", "top_components", basename(f))), row.names = FALSE)
}
