# p5_run.R -- P5 confirmatory run (45_CONFIRM_PLAN.md and its Amendment A): Paul, Pennell & Lemeshow (2013), then
# Kuss (2002) on its exactly stated parts. Built on p4_run.R's run_chunk and the DG2.1 arms (dg21_components.R,
# dg21_arms.R).
#
# Arms, all on one shared set of B = 199 plain-glm refits per data set; p = (1 + #{replicate >= observed}) / (B + 1);
# a failed refit or a non-finite statistic scores +Inf:
#   G-FIX3 (primary contender), MK-h (secondary), FQ (secondary), PROJ, PROJ-s, GP-bank, MINP-NF (NET = the frozen
#   DG2-ens hook, with FQ), HB, WMINP-65, IM_FULL, IM_DIAG (bootstrap and chi-square), FQ-chi2.
#   On the observed fit (published calibrations): Stukel; HL (g = 10; on Paul also g = 6, 18, 34, 66, 130 with
#   g <= n / 5); le Cessie; Copas RSS; on Kuss also McCullagh (grouped) and Osius-Rojek (ebrahim.gof; Farrington is not
#   in ebrahim.gof). HL, Copas, McCullagh and Osius-Rojek use ebrahim.gof's own context (.gof_context), as run.all.gof.
# Replicate statistics (observed + 199 refits) are stored in float64 in results/p5/stats, one RDS per row file,
# rewritten after each data set; the row is written after its statistics are saved. Errors are caught per data set
# (an NA row with fail = 1 and the message); parLapplyLB(chunk.size = 1); resume by rows on disk.
#
# Modes:
#   fp     Paul: fingerprints (20 seeds, code/paul2013_fingerprints.csv) and the HL generator check against Table II
#          (45 sec. 3); Kuss: fingerprints (code/kuss2002_fingerprints.csv) and the reported check against Kuss's
#          Tables I-II (45, dated note). No rival is scored.
#   time   10 data sets with every arm; prints the projected main wall time on 20 workers.
#   main   every cell.
# Usage: Rscript p5_run.R <fp|time|main> <paul|kuss> [workers] [paul: alt reps at n=1000] [paul: null reps at n=1000]
args <- commandArgs(TRUE)
MODE <- args[1]; BENCH <- args[2]
NW <- if (length(args) >= 3) as.integer(args[3]) else 20L
ALT1000 <- if (length(args) >= 4) as.integer(args[4]) else 1000L      # 45 sec. 4 cut 1
NUL1000 <- if (length(args) >= 5) as.integer(args[5]) else 500L       # 45 sec. 4 cut 2
HERE <- normalizePath(".")   # run every script from the archive root
PAP  <- HERE   # earlier project folder; its two shared files are now in code/common
P5 <- file.path(HERE, "results", "p5"); dir.create(P5, showWarnings = FALSE, recursive = TRUE)
ROWD <- file.path(P5, if (MODE == "time") "rows_time" else "rows"); dir.create(ROWD, showWarnings = FALSE, recursive = TRUE)
STATD <- if (MODE == "time") file.path(HERE, "results", "p5", "stats", "time") else file.path(HERE, "results", "p5", "stats"); dir.create(STATD, showWarnings = FALSE, recursive = TRUE)
source(file.path(HERE, "code", "designs", "paul2013_design.R")); source(file.path(HERE, "code", "designs", "kuss2002_design.R"))
PCELLS <- c(paste0("M", 1:6), paste0("N", 1:4))
HLG <- c(6L, 10L, 18L, 34L, 66L, 130L)
PV <- c("gfix3", "mkh", "gpbank", "fq", "fqchi2", "proj", "projs", "hb", "minpnf", "wminp65", "imfull", "imfull_chi2", "imdiag", "imdiag_chi2",
        "stukel", paste0("hl", HLG), "lc", "copas", "mcc", "osius")
COLS <- c("bench", "cell", "family", "n", "m", "kind", "rep", "dseed", "events", "n_fail", "fail", paste0("p_", PV),
          "fqdf", "df_imfull", "df_imdiag", "t_total", "t_build", "error")

## ---------------- fp ----------------
if (MODE == "fp") {
  suppressMessages(library(ebrahim.gof))
  hl10 <- function(X, y) {                            # fitted risks clipped to [1e-6, 1 - 1e-6], as .gof_context does
    X1 <- cbind(1, as.matrix(X)); f <- tryCatch(suppressWarnings(stats::glm.fit(X1, y, family = stats::binomial())), error = function(e) NULL)
    if (is.null(f)) return(NA_real_)
    ebrahim.gof:::gof_hl(list(y = y, ph = pmin(pmax(f$fitted.values, 1e-6), 1 - 1e-6), G = 10L))$Statistic
  }
  if (BENCH == "paul") {
    FPF <- file.path(HERE, "code", "designs", "paul2013_fingerprints.csv")
    fpr <- do.call(rbind, lapply(1:20, function(k) { cell <- PCELLS[((k - 1) %% 10) + 1]; n <- c(100L, 500L)[1 + (k > 10)]
      d <- make_paul(cell, n, 7050000L + k)
      data.frame(seed = 7050000L + k, cell = cell, n = n, events = sum(d$y), sum_x1 = sprintf("%.10f", sum(d$x$X1))) }))
    if (!file.exists(FPF)) { utils::write.csv(fpr, FPF, row.names = FALSE); cat("fingerprints written:", FPF, "\n")
    } else { old <- utils::read.csv(FPF, colClasses = c(sum_x1 = "character"))
      if (!identical(old$events, fpr$events) || !identical(old$sum_x1, fpr$sum_x1)) stop("Paul fingerprints differ from paul2013_fingerprints.csv")
      cat("fingerprints reproduced: 20 of 20\n") }
    ## generator check: HL (g = 10) noncentrality lambda-hat = mean(C10) - 8 against Table II (g = 10 column)
    TAB <- data.frame(cell = rep(paste0("M", 1:6), each = 2), n = rep(c(500L, 1000L), 6),
                      lambda = c(11.23, 23.42, 0.20, 0.18, 0.18, 0.29, 3.22, 6.56, 2.78, 5.78, 0.38, 1.26))
    jobs <- lapply(seq_len(nrow(TAB)), function(k) TAB[k, ])
    cl <- parallel::makeCluster(NW)
    parallel::clusterExport(cl, c("HERE", "hl10")); invisible(parallel::clusterEvalQ(cl, { source(file.path(HERE, "code", "designs", "paul2013_design.R")); suppressMessages(library(ebrahim.gof)); NULL }))
    res <- parallel::parLapplyLB(cl, jobs, function(r) { C <- vapply(1:1000, function(i) { d <- make_paul(r$cell, r$n, paul_seed(r$cell, r$n, i)); hl10(d$x, d$y) }, 0)
      data.frame(r, n_ok = sum(is.finite(C)), mean_C = mean(C, na.rm = TRUE), sd_C = stats::sd(C, na.rm = TRUE)) }, chunk.size = 1L)
    parallel::stopCluster(cl)
    G <- do.call(rbind, res); G$lambda_hat <- G$mean_C - 8
    G$se_comb <- sqrt(G$sd_C^2 / G$n_ok + (2 * 8 + 4 * pmax(G$lambda, 0)) / 5000)
    G$tol <- pmax(3 * G$se_comb, 0.10 * abs(G$lambda)); G$pass <- abs(G$lambda_hat - G$lambda) <= G$tol
    utils::write.csv(G, file.path(P5, "PAUL_FP_CHECK.csv"), row.names = FALSE)
    print(G, digits = 4, row.names = FALSE)
    cat(sprintf("generator check: %d of %d (model, n) pairs pass; trigger (a) %s\n", sum(G$pass), nrow(G), if (sum(!G$pass) >= 2) "FIRES" else "does not fire"))
  } else {
    FPF <- file.path(HERE, "code", "designs", "kuss2002_fingerprints.csv")
    fpr <- do.call(rbind, lapply(1:20, function(k) { cell <- KUSS_CELLS[((k - 1) %% 6) + 1]; M <- c(100L, 500L)[1 + (k > 10)]; m <- c(1L, 2L, 5L, 10L)[((k - 1) %% 4) + 1]
      d <- make_kuss(cell, M, m, 7550000L + k)
      data.frame(seed = 7550000L + k, cell = cell, M = M, m = m, events = sum(d$y), sum_x1 = sprintf("%.10f", sum(d$x$x1))) }))
    if (!file.exists(FPF)) { utils::write.csv(fpr, FPF, row.names = FALSE); cat("fingerprints written:", FPF, "\n")
    } else { old <- utils::read.csv(FPF, colClasses = c(sum_x1 = "character"))
      if (!identical(old$events, fpr$events) || !identical(old$sum_x1, fpr$sum_x1)) stop("Kuss fingerprints differ from kuss2002_fingerprints.csv")
      cat("fingerprints reproduced: 20 of 20\n") }
    ## reported check (45, dated note B1): on the main data sets (reps 1-500 nulls, 1-1000 alternatives), the rejection
    ## rate at .05 of Kuss's tests as ebrahim.gof computes them, against Kuss (2002) Tables I-II, constant constellations
    ## m = 1, 2, 5, 10 (published in per cent; M = 100 first, then M = 500). Declared generator reading: Pearson X2 on the
    ## nulls and C-hat (HL, g = 10) on the alternatives; the other four tests are implementation comparisons.
    PUB <- list(
      KN_unif = list(X2 = c(11.43, 8.00, 5.77, 4.60, 11.08, 8.17, 5.97, 5.37)),
      KN_norm = list(X2 = c(0.06, 1.14, 4.08, 4.94, 0.00, 1.02, 3.43, 4.57)),
      KN_3cov = list(X2 = c(0.47, 2.20, 4.71, 5.21, 0.00, 1.41, 4.01, 4.31)),
      KA_miss = list(Chat = c(4.29, 7.48, 18.89, 42.99, 5.60, 8.00, 18.90, 38.70), McC = c(5.81, 16.80, 36.05, 49.10, 4.20, 40.20, 83.80, 95.90),
                     IMDIAG = c(4.75, 6.45, 11.21, 20.53, 5.80, 6.60, 9.70, 17.30), RSS = c(5.34, 6.08, 9.48, 15.12, 4.80, 5.80, 8.00, 13.50),
                     XO = c(5.04, 13.10, 26.17, 34.93, 3.80, 37.60, 80.50, 94.60)),
      KA_od = list(Chat = c(4.59, 5.86, 11.04, 24.15, 4.60, 5.20, 11.10, 23.10), McC = c(6.26, 11.09, 20.42, 29.74, 4.70, 23.00, 52.40, 69.40),
                   IMDIAG = c(4.56, 5.04, 7.99, 13.20, 4.30, 4.00, 7.90, 12.30), RSS = c(5.06, 5.52, 7.39, 10.88, 4.50, 5.30, 5.70, 10.70),
                   XO = c(5.66, 8.67, 13.46, 17.76, 4.50, 21.10, 46.90, 64.50)),
      KA_clog = list(Chat = c(3.76, 3.79, 4.18, 4.14, 20.00, 19.70, 20.10, 19.50), McC = c(0.26, 1.22, 2.88, 4.98, 0.00, 0.10, 1.80, 3.70),
                     IMDIAG = c(8.70, 9.29, 8.94, 8.05, 54.10, 54.50, 55.00, 51.70), RSS = c(3.68, 3.86, 4.38, 4.83, 27.50, 27.70, 28.10, 26.70),
                     XO = c(0.23, 0.91, 1.55, 2.11, 0.00, 0.10, 1.30, 2.50)))
    jobs <- list(); for (cell in KUSS_CELLS) for (M in c(100L, 500L)) for (m in c(1L, 2L, 5L, 10L)) jobs[[length(jobs) + 1]] <- list(cell = cell, M = M, m = m)
    cl <- parallel::makeCluster(NW)
    parallel::clusterExport(cl, "HERE"); invisible(parallel::clusterEvalQ(cl, { source(file.path(HERE, "code", "designs", "kuss2002_design.R")); suppressMessages(library(ebrahim.gof)); NULL }))
    res <- parallel::parLapplyLB(cl, jobs, function(r) {
      null <- startsWith(r$cell, "KN"); nrep <- if (null) 500L else 1000L
      tests <- if (null) "X2" else c("Chat", "McC", "IMDIAG", "RSS", "XO")
      P <- t(vapply(seq_len(nrep), function(i) {
        d <- make_kuss(r$cell, r$M, r$m, kuss_seed(r$cell, r$M, r$m, i)); dd <- d$x; dd$y <- d$y
        g <- tryCatch(suppressWarnings(stats::glm(y ~ ., data = dd, family = stats::binomial())), error = function(e) NULL)
        if (is.null(g)) return(rep(NA_real_, length(tests)))
        if (null) {                                       # Pearson X2 over covariate patterns, df = J - (p + 1)
          pat <- d$pattern; ph <- as.numeric(tapply(g$fitted.values, pat, `[`, 1)); mj <- tabulate(pat); yj <- as.numeric(tapply(d$y, pat, sum))
          X2 <- sum((yj - mj * ph)^2 / (mj * ph * (1 - ph))); return(stats::pchisq(X2, length(mj) - length(stats::coef(g)), lower.tail = FALSE))
        }
        ctx <- suppressWarnings(ebrahim.gof:::.gof_context(g, NULL, NULL, G = 10L))
        pg <- function(f) tryCatch(as.numeric(f(ctx)$p_value), error = function(e) NA_real_)
        c(pg(ebrahim.gof:::gof_hl), pg(ebrahim.gof:::gof_mccullagh_grouped), pg(ebrahim.gof:::gof_im), pg(ebrahim.gof:::gof_copas), pg(ebrahim.gof:::gof_osius))
      }, numeric(length(tests))))
      P <- matrix(P, nrep)
      data.frame(cell = r$cell, M = r$M, m = r$m, test = tests, n_ok = colSums(is.finite(P)), ours = colMeans(P <= 0.05, na.rm = TRUE)) }, chunk.size = 1L)
    parallel::stopCluster(cl)
    G <- do.call(rbind, res)
    G$published <- mapply(function(cl, M, m, t) PUB[[cl]][[t]][4L * (M == 500L) + match(m, c(1L, 2L, 5L, 10L))] / 100, G$cell, G$M, G$m, G$test)
    G$primary <- G$test %in% c("X2", "Chat")
    Nk <- ifelse(G$M == 100L, 10000, 1000)
    G$se_comb <- sqrt(G$ours * (1 - G$ours) / G$n_ok + G$published * (1 - G$published) / Nk)
    G$tol <- pmax(3 * G$se_comb, 0.02); G$within <- abs(G$ours - G$published) <= G$tol
    utils::write.csv(G, file.path(P5, "KUSS_FP_CHECK.csv"), row.names = FALSE)
    print(G, digits = 3, row.names = FALSE)
    cat(sprintf("reported check (no trigger): declared generator reading (X2 nulls, C-hat alternatives) %d of %d within tolerance; other tests %d of %d\n",
                sum(G$within[G$primary]), sum(G$primary), sum(G$within[!G$primary]), sum(!G$primary)))
  }
  quit(save = "no")
}

## ---------------- jobs ----------------
jobs <- list(); addjob <- function(j) jobs[[length(jobs) + 1]] <<- j
chunk <- function(base, reps, CH = 10L) for (ch in split(reps, ceiling(seq_along(reps) / CH)))
  addjob(c(base, list(ids = ch, file = file.path(ROWD, sprintf("%s_%s_n%04d_m%02d_r%04d.csv", base$bench, base$cell, base$n, base$m, ch[1])))))
if (BENCH == "paul") {
  if (MODE == "time") {
    for (tc in list(c("M1", 100), c("M4", 100), c("N3", 100), c("M2", 500), c("M5", 500), c("N1", 500), c("M1", 1000), c("M4", 1000), c("M6", 1000), c("N3", 1000)))
      chunk(list(bench = "paul", cell = tc[1], family = if (startsWith(tc[1], "N")) "null" else tc[1], n = as.integer(tc[2]), m = 0L, kind = as.integer(startsWith(tc[1], "M"))), 1L, 1L)
  } else for (cell in PCELLS) for (n in c(100L, 500L, 1000L)) {
    alt <- startsWith(cell, "M")
    nrep <- if (alt) (if (n == 1000L) ALT1000 else 1000L) else (if (n == 1000L) NUL1000 else 500L)
    chunk(list(bench = "paul", cell = cell, family = if (alt) cell else "null", n = n, m = 0L, kind = as.integer(alt)), seq_len(nrep))
  }
} else {
  if (MODE == "time") {
    for (tc in list(c("KA_miss", 100, 1), c("KA_od", 100, 5), c("KA_clog", 500, 1), c("KA_miss", 500, 10), c("KN_3cov", 100, 2),
                    c("KN_3cov", 500, 1), c("KN_3cov", 500, 10), c("KN_unif", 500, 2), c("KN_norm", 100, 10), c("KA_od", 500, 2),
                    c("KA_clog", 100, 10), c("KN_3cov", 500, 5)))      # 12 data sets: 12 busy workers, as main (45 Amendment A.2)
      chunk(list(bench = "kuss", cell = tc[1], family = if (startsWith(tc[1], "KN")) "null" else tc[1], n = as.integer(tc[2]), m = as.integer(tc[3]),
                 kind = as.integer(startsWith(tc[1], "KA"))), 1L, 1L)
  } else for (cell in KUSS_CELLS) for (M in c(100L, 500L)) for (m in c(1L, 2L, 5L, 10L)) {
    alt <- startsWith(cell, "KA")
    nrep <- if (alt) 1000L else (if (cell == "KN_3cov" && nzchar(Sys.getenv("P5_KUSS_3COV_NULLS"))) as.integer(Sys.getenv("P5_KUSS_3COV_NULLS")) else 500L)
    chunk(list(bench = "kuss", cell = cell, family = if (alt) cell else "null", n = M, m = m, kind = as.integer(alt)), seq_len(nrep))
  }
}
done_reps <- function(f) {
  if (!file.exists(f)) return(integer(0)); L <- readLines(f, warn = FALSE); if (length(L) <= 1) return(integer(0))
  ok <- c(TRUE, lengths(regmatches(L[-1], gregexpr(",", L[-1]))) == length(COLS) - 1L); if (!all(ok)) writeLines(L[ok], f)
  if (sum(ok) <= 1) return(integer(0)); utils::read.csv(f)$rep
}
todo <- Filter(function(j) length(setdiff(j$ids, done_reps(j$file))) > 0, jobs)
todo <- todo[order(-vapply(todo, function(j) j$n * (1 + (j$cell == "KN_3cov")), 1))]
cat(sprintf("P5 %s %s | %d data sets in %d chunks | %d to do | %d workers | %s\n", MODE, BENCH, sum(lengths(lapply(jobs, `[[`, "ids"))),
            length(jobs), length(todo), NW, format(Sys.time()))); flush.console()

worker_init <- function() {
  source(file.path(HERE, "code", "common", "tier3_common.R"))                       # keep_rng
  source(file.path(HERE, "code", "designs", "paul2013_design.R")); source(file.path(HERE, "code", "designs", "kuss2002_design.R"))
  source(file.path(HERE, "code", "common", "s3_common.R")); source(file.path(HERE, "code", "common", "p3_common.R"))
  source(file.path(HERE, "code", "common", "dg21_components.R")); source(file.path(HERE, "code", "common", "dg21_arms.R"))
  suppressMessages({ library(ebrahim.gof); library(statmod) })
  src <- readLines(file.path(HERE, "code", "common", "lecessie_algebraic.R"))
  a <- grep("^lc_fast <- function", src); b <- a - 1 + grep("^}", src[a:length(src)])[1]
  eval(parse(text = src[a:b]), envir = globalenv())
  BANK <<- readRDS(file.path(HERE, "results", "s3", "bank.rds")); SUB <<- readRDS(file.path(HERE, "results", "p3", "d10_atom_subsample.rds"))
  source(file.path(HERE, "code", "common", "p4_net_hook.R"))                              # NET_STAT, frozen DG2-ens (sha256 checked)
  NULL
}

score_one <- function(j, i) {
  t0 <- proc.time()[["elapsed"]]; B <- 199L; LAMH <- c(6.25, 12.25, 20.25)
  hb_logbf <- function(R, d) { if (d == 0) return(0); s2 <- LAMH / d; v <- -d / 2 * log(1 + s2) + s2 * R / (2 * (1 + s2)); lse(v) - log(3) }
  minp2 <- function(t1, t2) {                                                   # p4_run.R, verbatim
    Tm <- cbind(t1, t2); Tm[is.na(Tm)] <- Inf; Bn <- nrow(Tm) - 1L
    pm <- sapply(1:2, function(k) { v <- Tm[, k]; vapply(seq_along(v), function(b) (1 + sum(v[-b] >= v[b])) / Bn, 0) })
    pmn <- apply(pm, 1, min); (1 + sum(pmn[-1] <= pmn[1])) / (Bn + 1)
  }
  stukel_pub <- function(fit) {                                                 # p4_run.R, verbatim
    ph <- as.numeric(stats::fitted(fit)); g <- stats::qlogis(ph)
    Z <- cbind(0.5 * g^2 * (ph >= 0.5), -0.5 * g^2 * (ph < 0.5))
    z <- suppressWarnings(as.numeric(statmod::glm.scoretest(fit, Z)))
    ok <- is.finite(z) & apply(Z, 2, function(v) any(v != 0)); z[!ok] <- NA
    fb <- if (all(ok)) 0L else if (any(ok)) 1L else 2L
    if (fb == 0L) stats::pchisq(sum(z^2), 2, lower.tail = FALSE) else if (fb == 1L) stats::pchisq(z[ok]^2, 1, lower.tail = FALSE) else NA
  }
  if (j$bench == "paul") { dseed <- paul_seed(j$cell, j$n, i); d <- make_paul(j$cell, j$n, dseed)
  } else { dseed <- kuss_seed(j$cell, j$n, j$m, i); d <- make_kuss(j$cell, j$n, j$m, dseed) }
  X <- as.matrix(d$x); dimnames(X) <- NULL; y <- d$y; n <- nrow(X); p <- ncol(X); X1 <- cbind(1, X)
  bseed <- dseed + 2080000000L
  fit_once <- function(yy) tryCatch(suppressWarnings(stats::glm.fit(X1, yy, family = stats::binomial())), error = function(e) NULL)
  f0 <- fit_once(y); if (is.null(f0)) stop("observed fit failed")
  RNGkind("L'Ecuyer-CMRG"); set.seed(bseed)
  YY <- matrix(NA_real_, n, B + 1L); PP <- YY; BETA <- matrix(NA_real_, p + 1L, B + 1L)
  YY[, 1] <- y; PP[, 1] <- f0$fitted.values; BETA[, 1] <- f0$coefficients
  for (b in seq_len(B)) { yb <- stats::rbinom(n, 1L, f0$fitted.values); fb <- fit_once(yb)
    if (!is.null(fb)) { YY[, b + 1L] <- yb; PP[, b + 1L] <- fb$fitted.values; BETA[, b + 1L] <- fb$coefficients } }
  YY[is.na(YY)] <- 0
  ok <- !is.na(PP[1, ]) & apply(BETA, 2, function(v) all(is.finite(v)))
  tb0 <- proc.time()[["elapsed"]]
  fx <- dg21_fixed(X, X, keepA = TRUE)
  As <- if (p == 1L) fx$A else ebrahim.gof:::.proj_weight(base::scale(X[, apply(X, 2, stats::sd) > 0, drop = FALSE]))
  t_build <- proc.time()[["elapsed"]] - tb0
  cp <- dg21_components(fx, X, YY, PP, BETA)
  im <- dg21_im(X, YY, PP, BETA)
  TP <- TPS <- RST <- RFQS <- THB <- TNET <- rep(Inf, B + 1L)
  for (b in which(ok & is.finite(cp$RQ))) {
    r <- YY[, b] - PP[, b]; w <- PP[, b] * (1 - PP[, b]); eta <- drop(X1 %*% BETA[, b])
    Mi <- tryCatch(solve(crossprod(X1 * w, X1)), error = function(e) NULL); if (is.null(Mi)) next
    TP[b] <- ebrahim.gof:::.proj_stat(r, fx$A); TPS[b] <- if (p == 1L) TP[b] else ebrahim.gof:::.proj_stat(r, As)
    Zst <- cbind(0.5 * eta^2 * (eta >= 0), -0.5 * eta^2 * (eta < 0))
    sv <- eff_SV(fx$Fq, r, w, X1, Mi); fq <- rao_of(sv$S, sv$V)
    sv <- eff_SV(Zst, r, w, X1, Mi); st <- rao_of(sv$S, sv$V)
    sv <- eff_SV(cbind(fx$Fq, Zst), r, w, X1, Mi); fqs <- rao_of(sv$S, sv$V)
    RST[b] <- st[["R"]]; RFQS[b] <- fqs[["R"]]
    THB[b] <- lse(c(hb_logbf(st[["R"]], st[["df"]]), hb_logbf(fq[["R"]], fq[["df"]]), hb_logbf(fqs[["R"]], fqs[["df"]]))) - log(3)
    v <- tryCatch(as.numeric(NET_STAT(X, YY[, b], list(coefficients = BETA[, b], fitted.values = PP[, b]))), error = function(e) NA_real_)
    TNET[b] <- if (length(v) == 1L && is.finite(v)) v else Inf
  }
  L <- cp$L; RQ <- cp$RQ
  mk <- function(wts, cols) dg21_rowlse(sweep(L[, cols, drop = FALSE], 2, log(wts), "+"))
  chi <- function(s, df) if (is.finite(s) && isTRUE(df > 0)) stats::pchisq(s, df, lower.tail = FALSE) else NA_real_
  pv <- c(gfix3 = dg21_boot_p(dg21_gate_stat(L, stats::setNames(rep(3, 7), DG21_OTHERS))),
          mkh = dg21_boot_p(mk(c(rep(1 / 6, 3), rep(1 / 10, 5)), c("I", "Q", "P", DG21_FAM))),
          gpbank = dg21_boot_p(mk(rep(1 / 5, 5), DG21_FAM)),
          fq = dg21_boot_p(RQ), fqchi2 = chi(RQ[1], cp$fqdf),
          proj = dg21_boot_p(TP), projs = dg21_boot_p(TPS), hb = dg21_boot_p(THB),
          minpnf = minp2(TNET, RQ), wminp65 = dg21_wminp_p(cbind(RQ, L[, DG21_FAM]), c(.65, rep(.07, 5))),
          imfull = dg21_boot_p(im$TF), imfull_chi2 = chi(im$TF[1], im$df[["full"]]),
          imdiag = dg21_boot_p(im$TD), imdiag_chi2 = chi(im$TD[1], im$df[["diag"]]))
  ## published tests on the observed fit
  dd <- as.data.frame(X); names(dd) <- paste0("v", seq_len(p)); dd$y <- y
  g0 <- suppressWarnings(stats::glm(y ~ ., data = dd, family = stats::binomial()))
  ctx <- keep_rng(tryCatch(suppressWarnings(ebrahim.gof:::.gof_context(g0, NULL, NULL, G = 10L)), error = function(e) NULL))
  pget <- function(f, cx) tryCatch(as.numeric(f(cx)$p_value), error = function(e) NA_real_)
  hls <- vapply(HLG, function(g) if (j$bench == "kuss" && g != 10L) NA_real_ else if (g > n / 5) NA_real_ else { cx <- ctx; cx$G <- g; pget(ebrahim.gof:::gof_hl, cx) }, 0)
  pub <- c(stukel = tryCatch(stukel_pub(g0), error = function(e) NA_real_), stats::setNames(hls, paste0("hl", HLG)),
           lc = tryCatch(unname(lc_fast(y, f0$fitted.values, X1, lapply(seq_len(p), function(q) X[, q]))["p"]), error = function(e) NA_real_),
           copas = pget(ebrahim.gof:::gof_copas, ctx),
           mcc = if (j$bench == "kuss") pget(ebrahim.gof:::gof_mccullagh_grouped, ctx) else NA_real_,
           osius = if (j$bench == "kuss") pget(ebrahim.gof:::gof_osius, ctx) else NA_real_)
  SM <- cbind(FQ = RQ, ST = RST, FQS = RFQS, HB = THB, PROJ = TP, PROJs = TPS, NET = TNET, IMFULL = im$TF, IMDIAG = im$TD, L)
  SM[is.na(SM)] <- Inf
  list(dseed = dseed, events = sum(y), n_fail = sum(!ok), pv = c(pv, pub)[PV], SM = SM, fqdf = cp$fqdf, dfim = im$df,
       t = proc.time()[["elapsed"]] - t0, tb = t_build)
}

run_chunk <- function(j) {
  done <- done_reps(j$file)
  if (!file.exists(j$file) || !length(done)) writeLines(paste(COLS, collapse = ","), j$file)
  sfile <- file.path(STATD, sub("csv$", "rds", basename(j$file)))
  for (i in j$ids) {
    if (i %in% done) next
    o <- tryCatch(score_one(j, i), error = function(e) e)
    if (inherits(o, "error")) {
      row <- c(j$bench, j$cell, j$family, j$n, j$m, j$kind, i, NA, NA, NA, 1, rep(NA, length(PV) + 5), gsub("[,\n\r\"]", " ", conditionMessage(o)))
    } else {
      stl <- if (file.exists(sfile)) readRDS(sfile) else list()                 # float64 replicate statistics first
      stl[[as.character(i)]] <- list(rep = i, dseed = o$dseed, SM = o$SM)
      tmp <- paste0(sfile, ".tmp"); saveRDS(stl, tmp); file.rename(tmp, sfile)
      row <- c(j$bench, j$cell, j$family, j$n, j$m, j$kind, i, o$dseed, o$events, o$n_fail, 0, sprintf("%.6g", o$pv),
               o$fqdf, o$dfim[["full"]], o$dfim[["diag"]], sprintf("%.2f", c(o$t, o$tb)), "")
    }
    stopifnot(length(row) == length(COLS))
    cat(paste(row, collapse = ","), "\n", sep = "", file = j$file, append = TRUE)
  }
  j$file
}

if (length(todo)) {
  t0 <- Sys.time(); cl <- parallel::makeCluster(min(NW, length(todo)))
  parallel::clusterExport(cl, c("COLS", "PV", "HLG", "HERE", "PAP", "STATD", "done_reps", "score_one")); invisible(parallel::clusterCall(cl, worker_init))
  res <- parallel::parLapplyLB(cl, todo, function(j, rc) tryCatch(rc(j), error = function(e) paste("FAILED:", conditionMessage(e))),
                               rc = run_chunk, chunk.size = 1L)
  parallel::stopCluster(cl); bad <- grep("^FAILED", unlist(res), value = TRUE)
  cat(sprintf("wall %.1f min | failed chunks %d | %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), length(bad), format(Sys.time())))
  if (length(bad)) cat(head(bad, 20), sep = "\n")
}
R <- do.call(rbind, lapply(Filter(file.exists, vapply(jobs, `[[`, "", "file")), utils::read.csv))
cat(sprintf("rows on disk: %d of %d | fail = 1: %d\n", if (is.null(R)) 0L else nrow(R), sum(lengths(lapply(jobs, `[[`, "ids"))),
            if (is.null(R)) 0L else sum(R$fail == 1)))
if (!is.null(R) && MODE == "time") {
  print(R[, c("cell", "n", "m", "rep", "fail", "p_gfix3", "p_mkh", "p_fq", "p_proj", "p_hl10", "t_total", "t_build", "error")])
  if (BENCH == "paul") {
    tn <- tapply(R$t_total, R$n, mean); cnt <- c(`100` = 6000 + 2000, `500` = 6000 + 2000, `1000` = 6 * ALT1000 + 4 * NUL1000)
    cat(sprintf("mean seconds per data set: %s\nprojected main wall time on %d workers: %.2f h (cut-dependent counts at n = 1000: %d alt, %d null per cell)\n",
                paste(sprintf("n=%s %.1f", names(tn), tn), collapse = "; "), NW, sum(tn[names(cnt)] * cnt) / NW / 3600, ALT1000, NUL1000))
  } else {
    R$grp <- paste0("M", R$n, ifelse(R$cell == "KN_3cov", "_3cov", "_1cov"))
    tg <- tapply(R$t_total, R$grp, mean)
    cnt <- c(M100_1cov = 4 * (3 * 1000 + 2 * 500), M500_1cov = 4 * (3 * 1000 + 2 * 500), M100_3cov = 4 * 500, M500_3cov = 4 * 500)
    cat(sprintf("mean seconds per data set: %s\nprojected main wall time on %d workers: %.2f h (3-covariate null part: %.2f h)\n",
                paste(sprintf("%s %.1f", names(tg), tg), collapse = "; "), NW, sum(tg[names(cnt)] * cnt, na.rm = TRUE) / NW / 3600,
                sum(tg[c("M100_3cov", "M500_3cov")] * cnt[c("M100_3cov", "M500_3cov")], na.rm = TRUE) / NW / 3600))
  }
}
