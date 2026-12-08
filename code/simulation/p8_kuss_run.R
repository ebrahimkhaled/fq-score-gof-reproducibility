# p8_kuss_run.R -- P8 Part K (51_P8_PLAN.md; copy of p7_kuss_run.R, new seed base): Kuss (2002) constant constellations on fresh seeds, RA-FQ with B = 999.
# Built from p6_run.R (Part C branch): same generators, arms and code.
#
# Data: make_kuss_con(), m = 1, 2, 5, 10; M = 100, 500; 500 data sets per cell (alternatives and nulls alike).
# Data seed 10,300,000 + 200,000 Midx + 20,000 c + 2,000 ci + rep (the p6_seed structure, new base); refits
# RNGkind("L'Ecuyer-CMRG"); set.seed(data + 2,080,000,000), then 999 refits in sequence, so refits 1-199 are those of a
# B = 199 run (asserted in smoke).
# Arms:
#   every P6 arm (p6_run.R score_one, verbatim) on fits 1-200 only, including RA-G, RA-G-McC and RA-FQ at B = 199,
#   X_F and McCullagh;
#   FQ999    p = (1 + #{R*_b >= R_obs}) / 1000; R = FQ's Rao statistic on all 1,000 fits (dg21_components' code; equal to
#            cp$RQ on fits 1-200, asserted on every data set); failed fit or non-finite R = +Inf;
#   RAFQ999  OFF (r < .5): = FQ999 (asserted); ON: p6_ra_minp(R, Farrington Z) over all 1,000 fits.
# Stored in float64 in results/p8/stats: R and Farrington's Z (TF) on all 1,000 fits, and P6's replicate-statistics
# matrix on fits 1-200; saved before the row is written. Errors are caught per data set. parLapplyLB(chunk.size = 1).
#
# Usage: Rscript p8_kuss_run.R <smoke|time|main> [workers]
args <- commandArgs(TRUE)
MODE <- if (length(args) >= 1) args[1] else stop("mode?")
NW <- if (length(args) >= 2) as.integer(args[2]) else 12L
HERE <- normalizePath(".")   # run every script from the archive root
PAP  <- HERE   # earlier project folder; its two shared files are now in code/common
SUBD <- switch(MODE, smoke = "rows_smoke", time = "rows_time", "rows")
ROWD <- file.path(HERE, "results", "p8", SUBD); dir.create(ROWD, showWarnings = FALSE, recursive = TRUE)
STATD <- if (MODE == "main") file.path(HERE, "results", "p8", "stats") else file.path(file.path(HERE, "results", "p8", "stats"), MODE); dir.create(STATD, showWarnings = FALSE, recursive = TRUE)
source(file.path(HERE, "code", "designs", "kuss2002_mixed.R"))
BB <- 999L
p7_seed <- function(cell, M, con, rep)
  20300000L + 200000L * match(M, c(100L, 500L)) + 20000L * (match(cell, KUSS_CELLS) - 1L) + 2000L * (match(con, KUSS_CONS) - 1L) + as.integer(rep)
PV <- c("gfix3", "mkh", "gpbank", "fq", "fqchi2", "proj", "projs", "hb", "minpnf", "wminp65", "imfull", "imfull_chi2", "imdiag", "imdiag_chi2",
        "stukel", "hl10", "lc", "copas", "mcc", "osius", "xf", "rag", "ragmcc", "rafq", "fq999", "rafq999")
COLS <- c("part", "cell", "family", "n", "con", "kind", "rep", "dseed", "events", "J", "r_share", "ra_on", "n_fail", "fail",
          paste0("p_", PV), "xf_z", "fqdf", "df_imfull", "df_imdiag", "n_fail999", "t_total", "t_build", "error")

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

score_one <- function(j, i, seedf = p7_seed, check = FALSE) {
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
  dseed <- seedf(j$cell, j$n, j$con, i); d <- make_kuss_con(j$cell, j$n, j$con, dseed)
  X <- as.matrix(d$x); dimnames(X) <- NULL; y <- d$y; n <- nrow(X); p <- ncol(X); X1 <- cbind(1, X)
  bseed <- dseed + 2080000000L
  fit_once <- function(yy) tryCatch(suppressWarnings(stats::glm.fit(X1, yy, family = stats::binomial())), error = function(e) NULL)
  f0 <- fit_once(y); if (is.null(f0)) stop("observed fit failed")
  RNGkind("L'Ecuyer-CMRG"); set.seed(bseed)
  YA <- matrix(NA_real_, n, BB + 1L); PA <- YA; BA <- matrix(NA_real_, p + 1L, BB + 1L)
  YA[, 1] <- y; PA[, 1] <- f0$fitted.values; BA[, 1] <- f0$coefficients
  for (b in seq_len(BB)) { yb <- stats::rbinom(n, 1L, f0$fitted.values); fb <- fit_once(yb)
    if (!is.null(fb)) { YA[, b + 1L] <- yb; PA[, b + 1L] <- fb$fitted.values; BA[, b + 1L] <- fb$coefficients } }
  YA[is.na(YA)] <- 0
  c200 <- seq_len(B + 1L); YY <- YA[, c200]; PP <- PA[, c200]; BETA <- BA[, c200, drop = FALSE]
  ## ---- p6_run.R score_one(), verbatim from here, on fits 1-200 ----
  ok <- !is.na(PP[1, ]) & apply(BETA, 2, function(v) all(is.finite(v)))
  tb0 <- proc.time()[["elapsed"]]
  fx <- dg21_fixed(X, X, keepA = TRUE)
  As <- if (p == 1L) fx$A else ebrahim.gof:::.proj_weight(base::scale(X[, apply(X, 2, stats::sd) > 0, drop = FALSE]))
  grp <- p6_groups(X); r_share <- p6_share(grp); ra_on <- r_share >= 0.5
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
    phc <- pmin(pmax(PP[, b], 1e-6), 1 - 1e-6)
    TF[b] <- p6_farrington(grp, YY[, b], phc)[["Z"]]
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
  SM <- cbind(SM, TF = TF, TMCC = TMCC)
  ## ---- end of the p6_run.R part ----
  ## R and Farrington's Z on all 1,000 fits (dg21_components' code for R; p6_run.R's for Z)
  Rall <- rep(Inf, BB + 1L); TFall <- rep(Inf, BB + 1L)
  for (b in seq_len(BB + 1L)) {
    if (is.na(PA[1, b]) || !all(is.finite(BA[, b]))) next
    w <- PA[, b] * (1 - PA[, b])
    Mi <- tryCatch(solve(crossprod(X1 * w, X1)), error = function(e) NULL); if (is.null(Mi)) next
    r <- YA[, b] - PA[, b]; sv <- eff_SV(fx$Fq, r, w, X1, Mi); Rall[b] <- rao_of(sv$S, sv$V)[["R"]]
    if (is.finite(Rall[b])) TFall[b] <- p6_farrington(grp, YA[, b], pmin(pmax(PA[, b], 1e-6), 1 - 1e-6))[["Z"]]
  }
  Rall[!is.finite(Rall)] <- Inf
  RQc <- RQ; RQc[!is.finite(RQc)] <- Inf
  if (!identical(Rall[c200], RQc)) stop("R on fits 1-200 differs from cp$RQ")
  if (!identical(TFall[c200], TF)) stop("Farrington Z on fits 1-200 differs from P6's TF")
  p999 <- dg21_boot_p(Rall)
  pra <- if (ra_on) p6_ra_minp(Rall, TFall) else p999
  out <- list(dseed = dseed, events = sum(y), J = grp$J, r = r_share, on = as.integer(ra_on), n_fail = sum(!ok),
              pv = c(pv, pub, ra, fq999 = p999, rafq999 = pra)[PV], xfz = xf[["Z"]], SM = SM, Rall = Rall, TFall = TFall,
              fqdf = cp$fqdf, dfim = im$df, n_fail999 = sum(!is.finite(Rall)), t = proc.time()[["elapsed"]] - t0, tb = t_build)
  if (check) {                                                                 # smoke: refits 1-199 = those of a B = 199 run
    RNGkind("L'Ecuyer-CMRG"); set.seed(bseed); Y2 <- matrix(NA_real_, n, B)
    for (b in seq_len(B)) Y2[, b] <- stats::rbinom(n, 1L, f0$fitted.values)
    out$check <- c(refits_equal_B199 = identical(Y2, unname(YA[, 2:(B + 1L)])))
  }
  out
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
      row <- c(j$part, j$cell, j$family, j$n, j$con, j$kind, i, rep(NA, 5), NA, 1, rep(NA, length(PV) + 7),
               gsub("[,\n\r\"]", " ", conditionMessage(o)))
    } else {
      stl <- if (file.exists(sfile)) readRDS(sfile) else list()                 # float64 statistics first
      stl[[as.character(i)]] <- list(rep = i, dseed = o$dseed, R = o$Rall, TF = o$TFall, SM = o$SM)
      tmp <- paste0(sfile, ".tmp"); saveRDS(stl, tmp); file.rename(tmp, sfile)
      row <- c(j$part, j$cell, j$family, j$n, j$con, j$kind, i, o$dseed, o$events, o$J, sprintf("%.4f", o$r), o$on, o$n_fail, 0,
               sprintf("%.6g", o$pv), sprintf("%.6g", o$xfz), o$fqdf, o$dfim[["full"]], o$dfim[["diag"]], o$n_fail999,
               sprintf("%.2f", c(o$t, o$tb)), "")
    }
    stopifnot(length(row) == length(COLS))
    cat(paste(row, collapse = ","), "\n", sep = "", file = j$file, append = TRUE)
  }
  j$file
}

## ---------------- smoke ----------------
if (MODE == "smoke") {
  worker_init()
  ## P6 Part C data sets (P6 seeds) whose rows are stored: every P6 arm must reproduce them exactly
  P6R <- file.path(HERE, "results", "p6", "rows"); allok <- TRUE
  cases <- list(list(cell = "KA_miss", M = 100L, con = "5", i = 1L), list(cell = "KA_clog", M = 100L, con = "1", i = 2L),
                list(cell = "KN_3cov", M = 100L, con = "2", i = 3L), list(cell = "KA_od", M = 500L, con = "10", i = 4L))
  for (cs in cases) {
    j <- list(part = "K", cell = cs$cell, family = if (startsWith(cs$cell, "KN")) "null" else cs$cell, n = cs$M, con = cs$con,
              kind = as.integer(startsWith(cs$cell, "KA")))
    o <- score_one(j, cs$i, seedf = p6_seed, check = TRUE)
    old <- utils::read.csv(file.path(P6R, sprintf("C_%s_M%03d_c%s_r0001.csv", cs$cell, cs$M, cs$con)), colClasses = c(con = "character"))
    old <- old[old$rep == cs$i, ]; P6V <- setdiff(PV, c("fq999", "rafq999"))
    new <- sprintf("%.6g", o$pv[P6V]); ref <- sprintf("%.6g", unlist(old[paste0("p_", P6V)]))
    same <- identical(new, ref) && old$dseed == o$dseed
    offeq <- o$on == 1L || identical(o$pv[["rafq999"]], o$pv[["fq999"]])
    allok <- allok && same && all(o$check) && offeq
    cat(sprintf("%s M=%d m=%s i=%d | P6 arms equal stored P6 row: %s | refits 1-199 = B=199 run: %s | R(1-200) = cp$RQ and Z(1-200) = P6 TF: asserted |",
                cs$cell, cs$M, cs$con, cs$i, same, o$check[["refits_equal_B199"]]),
        sprintf("r=%.2f on=%d | rafq %.3f fq999 %.4f rafq999 %.4f (OFF equality %s) | fails %d/%d | %.1f s\n", o$r, o$on, o$pv[["rafq"]],
                o$pv[["fq999"]], o$pv[["rafq999"]], offeq, o$n_fail, o$n_fail999, o$t))
    if (!same) print(rbind(new = new, stored = ref))
  }
  cat(if (allok) "SMOKE PASS\n" else "SMOKE FAIL\n")
  quit(save = "no", status = if (allok) 0 else 1)
}

## ---------------- jobs ----------------
jobs <- list(); addjob <- function(j) jobs[[length(jobs) + 1]] <<- j
chunk <- function(base, reps, CH = 10L) for (ch in split(reps, ceiling(seq_along(reps) / CH)))
  addjob(c(base, list(ids = ch, file = file.path(ROWD, sprintf("%s_%s_M%03d_c%s_r%04d.csv", base$part, base$cell, base$n, base$con, ch[1])))))
mk_job <- function(cell, M, con) list(part = "K", cell = cell, family = if (startsWith(cell, "KN")) "null" else cell, n = M, con = con,
                                      kind = as.integer(startsWith(cell, "KA")))
if (MODE == "time") {
  for (tc in list(c("KA_miss", 100, "1"), c("KA_od", 500, "10"), c("KA_clog", 500, "2"), c("KN_3cov", 500, "1"), c("KN_3cov", 100, "5"),
                  c("KN_unif", 100, "10"), c("KA_miss", 500, "5"), c("KA_od", 100, "2"), c("KA_clog", 100, "1"), c("KN_3cov", 500, "10"),
                  c("KN_norm", 500, "2"), c("KN_unif", 500, "1")))
    chunk(mk_job(tc[1], as.integer(tc[2]), tc[3]), 1L, 1L)
} else for (cell in KUSS_CELLS) for (M in c(100L, 500L)) for (con in c("1", "2", "5", "10")) chunk(mk_job(cell, M, con), 1:500)
todo <- Filter(function(j) length(setdiff(j$ids, done_reps(j$file))) > 0, jobs)
todo <- todo[order(-vapply(todo, function(j) j$n * (1 + 3 * (j$cell == "KN_3cov")), 1))]
cat(sprintf("P8 Kuss %s | %d data sets in %d chunks | %d to do | %d workers | %s\n", MODE, sum(lengths(lapply(jobs, `[[`, "ids"))),
            length(jobs), length(todo), NW, format(Sys.time()))); flush.console()
if (length(todo)) {
  t0 <- Sys.time(); cl <- parallel::makeCluster(min(NW, length(todo)))
  parallel::clusterExport(cl, c("COLS", "PV", "HERE", "PAP", "STATD", "BB", "p7_seed", "done_reps", "score_one")); invisible(parallel::clusterCall(cl, worker_init))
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
  print(R[, c("cell", "n", "con", "ra_on", "fail", "p_fq", "p_fq999", "p_rafq", "p_rafq999", "p_rag", "p_xf", "n_fail999", "t_total", "error")])
  R$grp <- paste0("M", R$n, ifelse(R$cell == "KN_3cov", "_3cov", "_1cov"))
  tg <- tapply(R$t_total, R$grp, mean)
  cnt <- c(M100_1cov = 4 * 5 * 500, M500_1cov = 4 * 5 * 500, M100_3cov = 4 * 500, M500_3cov = 4 * 500)
  cat(sprintf("mean seconds per data set: %s\nprojected Part K wall time on %d workers: %.2f h\n",
              paste(sprintf("%s %.1f", names(tg), tg), collapse = "; "), NW, sum(tg[names(cnt)] * cnt, na.rm = TRUE) / NW / 3600))
}
