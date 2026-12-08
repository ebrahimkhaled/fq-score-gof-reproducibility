# p6_run.R -- P6 confirmatory round: replication-aware G-FIX3 (RA-G) on Kuss (2002) (47_RA_PLAN.md).
# Built on p5_run.R's score_one and run_chunk (Kuss branch), with the pattern-level statistics of p6_tests.R.
#
# Arms: every P5 Kuss arm (G-FIX3, MK-h, GP-bank, FQ, FQ-chi2, PROJ, PROJ-s, HB, MINP-NF, WMINP-65, IM_FULL(-chi2),
# IM_DIAG(-chi2), Stukel, HL g = 10, le Cessie, Copas, McCullagh grouped, Osius-Rojek), plus
#   X_F      Farrington's standardized modified Pearson statistic, asymptotic upper one-sided normal p (as Kuss);
#   RA-G     switch ON (r >= .5): bootstrap min-p of the G-FIX3 statistic and Farrington's Z on the same 199 refits;
#            OFF: = G-FIX3;
#   RA-G-McC the same with McCullagh's grouped Z in place of Farrington's (secondary);
#   RA-FQ    the same with FQ's Rao statistic in place of G-FIX3's (secondary).
# Float64 replicate statistics (observed + 199 refits) for every bootstrap arm and component, including Farrington's Z
# (TF) and McCullagh's Z (TMCC) on every refit, in results/p6/stats; one RDS per row file, rewritten after each
# data set; the row is written after its statistics are saved. Errors are caught per data set (NA row, fail = 1).
# parLapplyLB(chunk.size = 1); resume by rows on disk.
#
# Modes:
#   smoke  in-process checks (47 sec. 8 "smoke test"): generator identity with make_kuss, pattern counts, McCullagh
#          equality with ebrahim.gof, X_F at m = 1, and one full scoring per constellation type
#   fpval  generator fingerprints (9,050,001-020) and the Farrington validation against Kuss Table II (47 sec. 4)
#   time   12 data sets on 12 workers; projected wall time of H + C
#   main   Part H (mixed constellations) or Part C (constant constellations, fresh seeds)
# Usage: Rscript p6_run.R <smoke|fpval|time|main> [H|C] [workers]
args <- commandArgs(TRUE)
MODE <- args[1]; PART <- if (length(args) >= 2) args[2] else "H"
NW <- if (length(args) >= 3) as.integer(args[3]) else 12L
HERE <- normalizePath(".")   # run every script from the archive root
PAP  <- HERE   # earlier project folder; its two shared files are now in code/common
P6 <- file.path(HERE, "results", "p6"); dir.create(P6, showWarnings = FALSE, recursive = TRUE)
ROWD <- file.path(P6, if (MODE == "time") "rows_time" else "rows"); dir.create(ROWD, showWarnings = FALSE, recursive = TRUE)
STATD <- if (MODE == "time") file.path(HERE, "results", "p6", "stats", "time") else file.path(HERE, "results", "p6", "stats"); dir.create(STATD, showWarnings = FALSE, recursive = TRUE)
source(file.path(HERE, "code", "designs", "kuss2002_mixed.R"))          # also sources kuss2002_design.R
PV <- c("gfix3", "mkh", "gpbank", "fq", "fqchi2", "proj", "projs", "hb", "minpnf", "wminp65", "imfull", "imfull_chi2", "imdiag", "imdiag_chi2",
        "stukel", "hl10", "lc", "copas", "mcc", "osius", "xf", "rag", "ragmcc", "rafq")
COLS <- c("part", "cell", "family", "n", "con", "kind", "rep", "dseed", "events", "J", "r_share", "ra_on", "n_fail", "fail",
          paste0("p_", PV), "xf_z", "fqdf", "df_imfull", "df_imdiag", "t_total", "t_build", "error")

worker_init <- function() {
  source(file.path(HERE, "code", "common", "tier3_common.R"))                       # keep_rng
  source(file.path(HERE, "code", "designs", "kuss2002_mixed.R"))
  source(file.path(HERE, "code", "common", "s3_common.R")); source(file.path(HERE, "code", "common", "p3_common.R"))
  source(file.path(HERE, "code", "common", "dg21_components.R")); source(file.path(HERE, "code", "common", "dg21_arms.R"))
  source(file.path(HERE, "code", "common", "p6_tests.R"))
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
  dseed <- p6_seed(j$cell, j$n, j$con, i); d <- make_kuss_con(j$cell, j$n, j$con, dseed)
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
  grp <- p6_groups(X); r_share <- p6_share(grp); ra_on <- r_share >= 0.5         # switch: X only (47 sec. 2 item 1)
  t_build <- proc.time()[["elapsed"]] - tb0
  cp <- dg21_components(fx, X, YY, PP, BETA)
  im <- dg21_im(X, YY, PP, BETA)
  TP <- TPS <- RST <- RFQS <- THB <- TNET <- TF <- TMCC <- rep(Inf, B + 1L)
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
    phc <- pmin(pmax(PP[, b], 1e-6), 1 - 1e-6)                                  # clipped as ebrahim.gof's context
    TF[b] <- p6_farrington(grp, YY[, b], phc)[["Z"]]                            # NA when every m_j = 1
    TMCC[b] <- p6_mccullagh(grp, YY[, b], phc)
  }
  L <- cp$L; RQ <- cp$RQ
  mk <- function(wts, cols) dg21_rowlse(sweep(L[, cols, drop = FALSE], 2, log(wts), "+"))
  chi <- function(s, df) if (is.finite(s) && isTRUE(df > 0)) stats::pchisq(s, df, lower.tail = FALSE) else NA_real_
  GST <- dg21_gate_stat(L, stats::setNames(rep(3, 7), DG21_OTHERS))
  pv <- c(gfix3 = dg21_boot_p(GST),
          mkh = dg21_boot_p(mk(c(rep(1 / 6, 3), rep(1 / 10, 5)), c("I", "Q", "P", DG21_FAM))),
          gpbank = dg21_boot_p(mk(rep(1 / 5, 5), DG21_FAM)),
          fq = dg21_boot_p(RQ), fqchi2 = chi(RQ[1], cp$fqdf),
          proj = dg21_boot_p(TP), projs = dg21_boot_p(TPS), hb = dg21_boot_p(THB),
          minpnf = minp2(TNET, RQ), wminp65 = dg21_wminp_p(cbind(RQ, L[, DG21_FAM]), c(.65, rep(.07, 5))),
          imfull = dg21_boot_p(im$TF), imfull_chi2 = chi(im$TF[1], im$df[["full"]]),
          imdiag = dg21_boot_p(im$TD), imdiag_chi2 = chi(im$TD[1], im$df[["diag"]]))
  ra <- if (ra_on) c(rag = p6_ra_minp(GST, TF), ragmcc = p6_ra_minp(GST, TMCC), rafq = p6_ra_minp(RQ, TF))
        else c(rag = pv[["gfix3"]], ragmcc = pv[["gfix3"]], rafq = pv[["fq"]])
  ## published tests on the observed fit
  dd <- as.data.frame(X); names(dd) <- paste0("v", seq_len(p)); dd$y <- y
  g0 <- suppressWarnings(stats::glm(y ~ ., data = dd, family = stats::binomial()))
  ctx <- keep_rng(tryCatch(suppressWarnings(ebrahim.gof:::.gof_context(g0, NULL, NULL, G = 10L)), error = function(e) NULL))
  pget <- function(f, cx) tryCatch(as.numeric(f(cx)$p_value), error = function(e) NA_real_)
  xf <- p6_farrington(grp, y, pmin(pmax(f0$fitted.values, 1e-6), 1 - 1e-6))
  pub <- c(stukel = tryCatch(stukel_pub(g0), error = function(e) NA_real_), hl10 = pget(ebrahim.gof:::gof_hl, ctx),
           lc = tryCatch(unname(lc_fast(y, f0$fitted.values, X1, lapply(seq_len(p), function(q) X[, q]))["p"]), error = function(e) NA_real_),
           copas = pget(ebrahim.gof:::gof_copas, ctx), mcc = pget(ebrahim.gof:::gof_mccullagh_grouped, ctx),
           osius = pget(ebrahim.gof:::gof_osius, ctx), xf = xf[["p"]])
  SM <- cbind(FQ = RQ, ST = RST, FQS = RFQS, HB = THB, PROJ = TP, PROJs = TPS, NET = TNET, IMFULL = im$TF, IMDIAG = im$TD, L)
  SM[is.na(SM)] <- Inf
  SM <- cbind(SM, TF = TF, TMCC = TMCC)                     # NA kept here: undefined (every m_j = 1), not failed
  list(dseed = dseed, events = sum(y), J = grp$J, r = r_share, on = as.integer(ra_on), n_fail = sum(!ok),
       pv = c(pv, pub, ra)[PV], xfz = xf[["Z"]], SM = SM, fqdf = cp$fqdf, dfim = im$df, t = proc.time()[["elapsed"]] - t0, tb = t_build)
}

done_reps <- function(f) {
  if (!file.exists(f)) return(integer(0)); L <- readLines(f, warn = FALSE); if (length(L) <= 1) return(integer(0))
  ok <- c(TRUE, lengths(regmatches(L[-1], gregexpr(",", L[-1]))) == length(COLS) - 1L); if (!all(ok)) writeLines(L[ok], f)
  if (sum(ok) <= 1) return(integer(0)); utils::read.csv(f)$rep
}

run_chunk <- function(j) {
  done <- done_reps(j$file)
  if (!file.exists(j$file) || !length(done)) writeLines(paste(COLS, collapse = ","), j$file)
  sfile <- file.path(STATD, sub("csv$", "rds", basename(j$file)))
  for (i in j$ids) {
    if (i %in% done) next
    o <- tryCatch(score_one(j, i), error = function(e) e)
    if (inherits(o, "error")) {
      row <- c(j$part, j$cell, j$family, j$n, j$con, j$kind, i, rep(NA, 5), NA, 1, rep(NA, length(PV) + 6),
               gsub("[,\n\r\"]", " ", conditionMessage(o)))
    } else {
      stl <- if (file.exists(sfile)) readRDS(sfile) else list()                 # float64 replicate statistics first
      stl[[as.character(i)]] <- list(rep = i, dseed = o$dseed, SM = o$SM)
      tmp <- paste0(sfile, ".tmp"); saveRDS(stl, tmp); file.rename(tmp, sfile)
      row <- c(j$part, j$cell, j$family, j$n, j$con, j$kind, i, o$dseed, o$events, o$J, sprintf("%.4f", o$r), o$on, o$n_fail, 0,
               sprintf("%.6g", o$pv), sprintf("%.6g", o$xfz), o$fqdf, o$dfim[["full"]], o$dfim[["diag"]], sprintf("%.2f", c(o$t, o$tb)), "")
    }
    stopifnot(length(row) == length(COLS))
    cat(paste(row, collapse = ","), "\n", sep = "", file = j$file, append = TRUE)
  }
  j$file
}

## ---------------- smoke ----------------
if (MODE == "smoke") {
  worker_init(); source(file.path(HERE, "code", "designs", "kuss2002_design.R"))
  cat("1. constant constellations reproduce make_kuss exactly:\n")
  for (cs in list(c("KA_miss", 100, 1), c("KA_od", 500, 5), c("KN_3cov", 100, 2), c("KA_clog", 500, 10))) {
    a <- make_kuss(cs[1], as.integer(cs[2]), as.integer(cs[3]), 123457L); b <- make_kuss_con(cs[1], as.integer(cs[2]), cs[3], 123457L)
    cat(sprintf("   %s M=%s m=%s identical: %s\n", cs[1], cs[2], cs[3], identical(a$y, b$y) && identical(a$x, b$x) && identical(a$pattern, b$pattern)))
  }
  cat("2. mixed pattern counts (largest remainder) and the share r:\n")
  for (M in c(100L, 500L)) for (con in c("1-2", "1-10")) { n <- kuss_counts(M, con); s <- kuss_sizes(M, con)
    cat(sprintf("   M=%d %-4s counts %s | patterns %d | obs %d | pattern shares %s | r = %.3f\n", M, con, paste(names(n), n, sep = ":", collapse = " "),
                sum(n), sum(s), paste(sprintf("%.3f", n / sum(n)), collapse = "/"), sum(s[s >= 2]) / M)) }
  cat("3. McCullagh (fast, grouped) equals ebrahim.gof's gof_mccullagh_grouped; Farrington at m = 1:\n")
  for (k in 1:6) {
    con <- c("1-2", "1-10", "5", "1", "2", "10")[k]; cell <- c("KA_od", "KA_miss", "KN_3cov", "KA_clog", "KN_unif", "KN_norm")[k]
    d <- make_kuss_con(cell, 100L, con, 555000L + k); X <- as.matrix(d$x); dimnames(X) <- NULL
    dd <- as.data.frame(X); names(dd) <- paste0("v", seq_len(ncol(X))); dd$y <- d$y
    g0 <- suppressWarnings(stats::glm(y ~ ., data = dd, family = stats::binomial()))
    ctx <- suppressWarnings(ebrahim.gof:::.gof_context(g0, NULL, NULL, G = 10L)); gr <- p6_groups(X)
    mine <- p6_mccullagh(gr, d$y, ctx$ph); pkg <- ebrahim.gof:::gof_mccullagh_grouped(ctx)$Statistic
    xf <- p6_farrington(gr, d$y, ctx$ph)
    cat(sprintf("   %s %-4s J=%d r=%.2f | McC fast %.10f pkg %.10f diff %.1e | X_F %.4f Z %s p %.4f\n", cell, con, gr$J, p6_share(gr), mine, pkg,
                abs(mine - pkg), xf[["XF"]], format(round(xf[["Z"]], 4)), xf[["p"]]))
  }
  cat("4. full scoring, one data set per constellation type (smoke seeds 556001-556006, not main seeds):\n")
  p6_seed <<- function(cell, M, con, rep) 556000L + as.integer(rep)              # smoke only: keep main seeds untouched
  for (k in 1:6) {
    j <- list(part = "S", cell = c("KA_miss", "KA_od", "KA_clog", "KN_3cov", "KN_unif", "KA_miss")[k], n = c(100L, 500L, 100L, 100L, 500L, 100L)[k],
              con = c("1-2", "1-10", "1", "5", "2", "10")[k])
    o <- score_one(j, k)
    cat(sprintf("   %s M=%d %-4s J=%d r=%.2f on=%d | gfix3 %.3f rag %.3f ragmcc %.3f fq %.3f rafq %.3f xf %.3f mcc %.3f | n_fail %d | %.1f s\n",
                j$cell, j$n, j$con, o$J, o$r, o$on, o$pv[["gfix3"]], o$pv[["rag"]], o$pv[["ragmcc"]], o$pv[["fq"]], o$pv[["rafq"]], o$pv[["xf"]],
                o$pv[["mcc"]], o$n_fail, o$t))
    if (!o$on) stopifnot(o$pv[["rag"]] == o$pv[["gfix3"]], o$pv[["rafq"]] == o$pv[["fq"]])
    stopifnot(length(o$pv) == length(PV), !anyNA(o$pv[c("gfix3", "rag", "ragmcc", "rafq", "fq")]))
  }
  quit(save = "no")
}

## ---------------- fpval ----------------
if (MODE == "fpval") {
  source(file.path(HERE, "code", "common", "p6_tests.R")); suppressMessages(library(ebrahim.gof))
  FPF <- file.path(HERE, "code", "designs", "kuss2002_mixed_fingerprints.csv")
  fpr <- do.call(rbind, lapply(1:20, function(k) { cell <- KUSS_CELLS[((k - 1) %% 6) + 1]; M <- c(100L, 500L)[1 + (k > 10)]; con <- KUSS_CONS[((k - 1) %% 6) + 1]
    d <- make_kuss_con(cell, M, con, 9050000L + k)
    data.frame(seed = 9050000L + k, cell = cell, M = M, con = con, events = sum(d$y), sum_x1 = sprintf("%.10f", sum(d$x$x1))) }))
  if (!file.exists(FPF)) { utils::write.csv(fpr, FPF, row.names = FALSE); cat("fingerprints written:", FPF, "\n")
  } else { old <- utils::read.csv(FPF, colClasses = c(sum_x1 = "character", con = "character"))
    if (!identical(old$events, fpr$events) || !identical(old$sum_x1, fpr$sum_x1)) stop("P6 fingerprints differ from kuss2002_mixed_fingerprints.csv")
    cat("fingerprints reproduced: 20 of 20\n") }
  ## Kuss Table II, X_F, per cent; constellations in KUSS_CONS order (1, 2, 5, 10, 1-2, 1-10)
  PUB <- list(KA_miss = list(`100` = c(0.00, 18.20, 36.59, 48.96, 15.32, 32.00), `500` = c(0.00, 41.70, 85.00, 95.90, 35.00, 82.10)),
              KA_od   = list(`100` = c(0.00, 12.08, 20.71, 29.58, 10.20, 18.71), `500` = c(0.00, 23.20, 52.10, 69.90, 21.30, 46.40)),
              KA_clog = list(`100` = c(0.00, 6.16, 6.93, 8.32, 5.85, 5.64),      `500` = c(0.00, 6.70, 10.60, 12.60, 6.30, 5.90)))
  jobs <- list(); for (cell in KUSS_CELLS) for (M in c(100L, 500L)) for (con in KUSS_CONS) jobs[[length(jobs) + 1]] <- list(cell = cell, M = M, con = con)
  cl <- parallel::makeCluster(NW)
  parallel::clusterExport(cl, "HERE"); invisible(parallel::clusterEvalQ(cl, { source(file.path(HERE, "code", "designs", "kuss2002_mixed.R")); source(file.path(HERE, "code", "common", "p6_tests.R"))
    suppressMessages(library(ebrahim.gof)); NULL }))
  res <- parallel::parLapplyLB(cl, jobs, function(r) {
    nrep <- if (r$M == 100L) 400L else 200L
    Z <- t(vapply(seq_len(nrep), function(i) {
      d <- make_kuss_con(r$cell, r$M, r$con, p6_val_seed(r$cell, r$M, r$con, i)); X <- as.matrix(d$x); dimnames(X) <- NULL
      f <- tryCatch(suppressWarnings(stats::glm.fit(cbind(1, X), d$y, family = stats::binomial())), error = function(e) NULL)
      if (is.null(f)) return(c(NA_real_, NA_real_))
      xf <- p6_farrington(p6_groups(X), d$y, pmin(pmax(f$fitted.values, 1e-6), 1 - 1e-6)); c(xf[["Z"]], xf[["p"]])
    }, c(0, 0)))
    data.frame(cell = r$cell, M = r$M, con = r$con, n = nrep, n_ok = sum(!is.na(Z[, 2])), ours = mean(Z[, 2] <= 0.05, na.rm = TRUE),
               z_mean = mean(Z[, 1], na.rm = TRUE), z_sd = stats::sd(Z[, 1], na.rm = TRUE)) }, chunk.size = 1L)
  parallel::stopCluster(cl)
  G <- do.call(rbind, res)
  G$kind <- ifelse(startsWith(G$cell, "KA"), "alternative (validated)", "null (reported only)")
  G$published <- mapply(function(cl, M, con) if (startsWith(cl, "KA")) PUB[[cl]][[as.character(M)]][match(con, KUSS_CONS)] / 100 else NA_real_, G$cell, G$M, G$con)
  Nk <- ifelse(G$M == 100L, 10000, 1000)
  G$se_comb <- sqrt(G$ours * (1 - G$ours) / G$n_ok + G$published * (1 - G$published) / Nk)
  G$tol <- pmax(3 * G$se_comb, 0.10 * G$published); G$abs_diff <- abs(G$ours - G$published)
  G$pass <- ifelse(G$published == 0, G$ours < 0.01, G$abs_diff <= G$tol)
  utils::write.csv(G, file.path(P6, "FARRINGTON_VALIDATION.csv"), row.names = FALSE)
  A <- G[startsWith(G$cell, "KA"), ]
  print(A[, c("cell", "M", "con", "n_ok", "ours", "published", "tol", "abs_diff", "pass")], digits = 3, row.names = FALSE)
  cat("\nnull cells (reported only; X_F asymptotic rejection at .05, mean and sd of Z):\n")
  print(G[!startsWith(G$cell, "KA"), c("cell", "M", "con", "n_ok", "ours", "z_mean", "z_sd")], digits = 3, row.names = FALSE)
  ok <- mean(A$pass) >= 0.8 && all(A$abs_diff <= 0.15) && all(A$ours[A$published == 0] < 0.01)
  cat(sprintf("\nFarrington validation (47 sec. 4): %d of %d cells pass (%.0f%%; need 80%%); max |ours - Kuss| = %.3f (need <= .15); m = 1 cells below .01: %s -> %s\n",
              sum(A$pass), nrow(A), 100 * mean(A$pass), max(A$abs_diff), all(A$ours[A$published == 0] < 0.01), if (ok) "PASS" else "FAIL"))
  quit(save = "no")
}

## ---------------- jobs ----------------
jobs <- list(); addjob <- function(j) jobs[[length(jobs) + 1]] <<- j
chunk <- function(base, reps, CH = 10L) for (ch in split(reps, ceiling(seq_along(reps) / CH)))
  addjob(c(base, list(ids = ch, file = file.path(ROWD, sprintf("%s_%s_M%03d_c%s_r%04d.csv", base$part, base$cell, base$n, base$con, ch[1])))))
mk_job <- function(part, cell, M, con) list(part = part, cell = cell, family = if (startsWith(cell, "KN")) "null" else cell, n = M, con = con,
                                            kind = as.integer(startsWith(cell, "KA")))
if (MODE == "time") {
  for (tc in list(c("KA_miss", 100, "1-2"), c("KA_od", 500, "1-10"), c("KA_clog", 500, "1-2"), c("KN_3cov", 500, "1-10"), c("KN_3cov", 100, "1-2"),
                  c("KN_unif", 100, "1-10"), c("KA_miss", 500, "10"), c("KA_od", 100, "5"), c("KA_clog", 500, "1"), c("KN_3cov", 500, "2"),
                  c("KN_norm", 500, "5"), c("KA_miss", 100, "1")))
    chunk(mk_job(if (grepl("-", tc[3])) "H" else "C", tc[1], as.integer(tc[2]), tc[3]), 1L, 1L)
} else {
  cons <- if (PART == "H") c("1-2", "1-10") else c("1", "2", "5", "10")
  for (cell in KUSS_CELLS) for (M in c(100L, 500L)) for (con in cons)
    chunk(mk_job(PART, cell, M, con), seq_len(if (startsWith(cell, "KA")) 1000L else 500L))
}
todo <- Filter(function(j) length(setdiff(j$ids, done_reps(j$file))) > 0, jobs)
todo <- todo[order(-vapply(todo, function(j) j$n * (1 + 3 * (j$cell == "KN_3cov")), 1))]
cat(sprintf("P6 %s %s | %d data sets in %d chunks | %d to do | %d workers | %s\n", MODE, PART, sum(lengths(lapply(jobs, `[[`, "ids"))),
            length(jobs), length(todo), NW, format(Sys.time()))); flush.console()
if (length(todo)) {
  t0 <- Sys.time(); cl <- parallel::makeCluster(min(NW, length(todo)))
  parallel::clusterExport(cl, c("COLS", "PV", "HERE", "PAP", "STATD", "done_reps", "score_one")); invisible(parallel::clusterCall(cl, worker_init))
  res <- parallel::parLapplyLB(cl, todo, function(j, rc) tryCatch(rc(j), error = function(e) paste("FAILED:", conditionMessage(e))),
                               rc = run_chunk, chunk.size = 1L)
  parallel::stopCluster(cl); bad <- grep("^FAILED", unlist(res), value = TRUE)
  cat(sprintf("wall %.1f min | failed chunks %d | %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), length(bad), format(Sys.time())))
  if (length(bad)) cat(head(bad, 20), sep = "\n")
}
R <- do.call(rbind, lapply(Filter(file.exists, vapply(jobs, `[[`, "", "file")), utils::read.csv, colClasses = c(con = "character")))
cat(sprintf("rows on disk: %d of %d | fail = 1: %d\n", if (is.null(R)) 0L else nrow(R), sum(lengths(lapply(jobs, `[[`, "ids"))),
            if (is.null(R)) 0L else sum(R$fail == 1)))
if (!is.null(R) && MODE == "time") {
  print(R[, c("cell", "n", "con", "J", "r_share", "ra_on", "fail", "p_gfix3", "p_rag", "p_ragmcc", "p_rafq", "p_xf", "p_mcc", "t_total", "t_build", "error")])
  R$grp <- paste0("M", R$n, ifelse(R$cell == "KN_3cov", "_3cov", "_1cov"))
  tg <- tapply(R$t_total, R$grp, mean)
  per <- function(ncon) c(M100_1cov = ncon * (3 * 1000 + 2 * 500), M500_1cov = ncon * (3 * 1000 + 2 * 500), M100_3cov = ncon * 500, M500_3cov = ncon * 500)
  hH <- sum(tg[names(per(2))] * per(2), na.rm = TRUE) / NW / 3600; hC <- sum(tg[names(per(4))] * per(4), na.rm = TRUE) / NW / 3600
  cat(sprintf("mean seconds per data set: %s\nprojected wall time on %d workers: Part H %.2f h, Part C %.2f h, H + C %.2f h\n",
              paste(sprintf("%s %.1f", names(tg), tg), collapse = "; "), NW, hH, hC, hH + hC))
}
