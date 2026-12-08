# p8_liu_run.R -- P8 Part L (51_P8_PLAN.md; copy of p7_liu_run.R, new seed base): Liu et al. (2024) on fresh seeds, RA-FQ with B = 999 refits.
# Built from dg21_run.R (Liu branch): same job layout, generator, seeding rule and arms.
#
# Data: gen_liu(), data seed_at(liu_seed(23,101,000, S, k, ci, i)); n = 50, 100, 500; nulls i = 1001-1400 (400 per S x n),
# alternatives ci = 2-5 (C = .25, .5, .75, 1), i = 1-200. Refits: seed_at(data + 2,050,000,000) with P1's tie-break
# draw, then 999 refits drawn in sequence, so refits 1-199 are exactly those of a B = 199 run (asserted in smoke).
# Arms:
#   every DG2.1 arm of dg21_run.R, computed on fits 1-200 only (observed + the first 199 refits), code verbatim;
#   published tests on the observed fit, coded as in p6_run.R: Stukel, HL (g = 10), le Cessie, Copas, Osius-Rojek;
#   FQ999    p = (1 + #{R*_b >= R_obs}) / 1000 over all 999 refits; R = FQ's Rao statistic (eff_SV(fx$Fq) / rao_of, the
#            code of dg21_components); a failed fit or non-finite R is +Inf; R on fits 1-200 equals cp$RQ (asserted);
#   RAFQ999  = FQ999 when the switch is OFF (r < .5; asserted); ON: p6_ra_minp(R, Farrington Z) over all 1,000 fits.
# R on all 1,000 fits (and Farrington's Z when ON) is stored in float64 in results/p8/stats, one RDS per row file,
# saved before the row is written. Errors are caught per data set (NA row, fail = 1). parLapplyLB(chunk.size = 1).
#
# Usage: Rscript p8_liu_run.R <smoke|time|main> [workers]
args <- commandArgs(TRUE)
MODE <- if (length(args) >= 1) args[1] else stop("mode?")
NW   <- if (length(args) >= 2) as.integer(args[2]) else 12L
HERE <- normalizePath(".")   # run every script from the archive root
PAP  <- HERE   # earlier project folder; its two shared files are now in code/common
SUBD <- switch(MODE, smoke = "rows_smoke", time = "rows_time", "rows")
ROWD <- file.path(HERE, "results", "p8", SUBD); dir.create(ROWD, showWarnings = FALSE, recursive = TRUE)
STATD <- if (MODE == "main") file.path(HERE, "results", "p8", "stats") else file.path(file.path(HERE, "results", "p8", "stats"), MODE); dir.create(STATD, showWarnings = FALSE, recursive = TRUE)
LIU_BASE <- 23101000L; BB <- 999L
GSEEDS <- c(4101L, 4102L, 4103L)
PARMS <- c("DG21G", paste0("DG21G_s", GSEEDS), "BICMIX", "GFIX3", "WMINP65", "FQ", "Q", "FQ_chi2", "MKH", "GPBANK",
           "PROJ", "PROJs", "HB", "ST", "MINPNF", "DG2ENS", "IMFULL", "IMFULL_chi2", "IMDIAG", "IMDIAG_chi2")
PUBS <- c("Stukel", "HL", "LC", "Copas", "Osius")
NEWP <- c("FQ999", "RAFQ999")
COLS <- c("bench", "cell", "family", "n", "kind", "ci", "C", "rep", "dseed", "events", "p_cov", "poly", "shape",
          "n_fail", "fail", paste0("p_", c(PARMS, PUBS, NEWP)), paste0("pen_", c("I", "P", "F1", "F2", "F3", "F4", "F5")),
          "fqdf", "r_share", "ra_on", "n_fail999", "t_total", "error")

jobs <- list(); addjob <- function(j) jobs[[length(jobs) + 1]] <<- j
chunked <- function(base, ids, CH = 10L) for (ch in split(ids, ceiling(seq_along(ids) / CH)))
  addjob(c(base, list(ids = ch, file = file.path(ROWD, sprintf("%s_%s_n%03d_k%d_c%d_r%04d.csv", base$bench, base$cell, base$n, base$kind, base$ci, ch[1])))))
CS <- c(0, .25, .5, .75, 1)
if (MODE == "main") {
  for (S in 1:4) for (n in c(50L, 100L, 500L)) {
    chunked(list(bench = "liu", cell = paste0("S", S), family = paste0("S", S), S = S, n = n, kind = 0L, ci = 0L, C = 0), 1001:1400)
    for (ci in 2:5) chunked(list(bench = "liu", cell = paste0("S", S), family = paste0("S", S), S = S, n = n, kind = 2L, ci = ci, C = CS[ci]), 1:200)
  }
} else if (MODE == "time") {                                     # 12 data sets (12 busy workers): S1-S4 at n = 500, 100, 50
  for (tc in list(c(1, 500, 0, 0), c(2, 500, 2, 5), c(3, 500, 2, 3), c(4, 500, 0, 0), c(1, 100, 2, 4), c(2, 100, 0, 0),
                  c(3, 100, 2, 2), c(4, 100, 2, 5), c(1, 50, 2, 2), c(2, 50, 2, 3), c(3, 50, 0, 0), c(4, 50, 2, 4))) {
    S <- tc[1]; n <- as.integer(tc[2]); k <- as.integer(tc[3]); ci <- as.integer(tc[4])
    chunked(list(bench = "liu", cell = paste0("S", S), family = paste0("S", S), S = S, n = n, kind = k, ci = ci, C = CS[max(ci, 1)] * (k > 0)),
            if (k == 0L) 1001L else 1L, 1L)
  }
}
WDIR <- file.path(HERE, "results", "dg21", "weights")
SHA <- utils::read.table(file.path(WDIR, "SHA256.txt"), header = FALSE, col.names = c("sha", "file"), stringsAsFactors = FALSE)
got <- vapply(SHA$file, function(f) digest::digest(file = file.path(WDIR, f), algo = "sha256"), "")
if (!all(got == SHA$sha)) stop("gate weights differ from the frozen SHA256.txt")
cat(sprintf("frozen gate: %d weight files match SHA256.txt\n", nrow(SHA)))

worker_init <- function() {
  source(file.path(HERE, "code", "common", "tier3_common.R"))               # gen_liu, liu_seed, seed_at, keep_rng
  source(file.path(HERE, "code", "common", "s3_common.R"))
  source(file.path(HERE, "code", "common", "p3_common.R")); source(file.path(HERE, "code", "common", "dg21_components.R"))
  source(file.path(HERE, "code", "common", "dg21_arms.R")); source(file.path(HERE, "code", "common", "dg21_gate.R"))
  source(file.path(HERE, "code", "common", "dg21_prior.R")); source(file.path(HERE, "code", "common", "dg2_features.R"))
  source(file.path(HERE, "code", "common", "p6_tests.R"))
  suppressMessages({ library(ebrahim.gof); library(statmod) })
  src <- readLines(file.path(HERE, "code", "common", "lecessie_algebraic.R"))
  a <- grep("^lc_fast <- function", src); b <- a - 1 + grep("^}", src[a:length(src)])[1]
  eval(parse(text = src[a:b]), envir = globalenv())
  BANK <<- readRDS(file.path(HERE, "results", "s3", "bank.rds")); SUB <<- readRDS(file.path(HERE, "results", "p3", "d10_atom_subsample.rds"))
  GATES <<- lapply(c(4101L, 4102L, 4103L), function(s) dg21_load_gate(file.path(WDIR, paste0("seed", s))))
  NETS <<- lapply(c(3201L, 3202L, 3203L), function(s) dg2_load_net(file.path(HERE, "results", "dg2", "weights", paste0("seed", s))))
  NULL
}

one_set <- function(j, i, base = LIU_BASE, check = FALSE) {
  t0 <- proc.time()[["elapsed"]]; B <- 199L
  poly <- NA; shape <- ""; fam <- j$family; n <- j$n
  stukel_pub <- function(fit) {                                         # p6_run.R, verbatim
    ph <- as.numeric(stats::fitted(fit)); g <- stats::qlogis(ph)
    Z <- cbind(0.5 * g^2 * (ph >= 0.5), -0.5 * g^2 * (ph < 0.5))
    z <- suppressWarnings(as.numeric(statmod::glm.scoretest(fit, Z)))
    ok <- is.finite(z) & apply(Z, 2, function(v) any(v != 0)); z[!ok] <- NA
    fb <- if (all(ok)) 0L else if (any(ok)) 1L else 2L
    if (fb == 0L) stats::pchisq(sum(z^2), 2, lower.tail = FALSE) else if (fb == 1L) stats::pchisq(z[ok]^2, 1, lower.tail = FALSE) else NA
  }
  dseed <- liu_seed(base, j$S, j$kind, j$ci, i); seed_at(dseed); dat <- gen_liu(n, j$S, j$C)
  X <- as.matrix(dat[, setdiff(names(dat), "y"), drop = FALSE]); y <- dat$y
  bseed_fun <- function() { seed_at(dseed + 2050000000L); if (any(apply(X, 2, anyDuplicated) > 0L)) sample.int(nrow(X)) else NULL }
  n <- nrow(X); p <- ncol(X); X1 <- cbind(1, X)
  fit_once <- function(yy) tryCatch(suppressWarnings(stats::glm.fit(X1, yy, family = stats::binomial())), error = function(e) NULL)
  f0 <- fit_once(y); if (is.null(f0)) stop("observed fit failed")
  tb <- bseed_fun()
  YA <- matrix(NA_real_, n, BB + 1L); PA <- YA; BA <- matrix(NA_real_, p + 1L, BB + 1L)
  YA[, 1] <- y; PA[, 1] <- f0$fitted.values; BA[, 1] <- f0$coefficients
  for (b in seq_len(BB)) {                                               # 999 refits in sequence; 1-199 = a B = 199 run
    yb <- stats::rbinom(n, 1L, f0$fitted.values); fb <- fit_once(yb)
    if (!is.null(fb)) { YA[, b + 1L] <- yb; PA[, b + 1L] <- fb$fitted.values; BA[, b + 1L] <- fb$coefficients }
  }
  YA[is.na(YA)] <- 0
  c200 <- seq_len(B + 1L); YY <- YA[, c200]; PP <- PA[, c200]; BETA <- BA[, c200, drop = FALSE]
  ## ---- dg21_run.R one_set(), verbatim from here, on fits 1-200 ----
  fx <- dg21_fixed(X, X, keepA = TRUE); cp <- dg21_components(fx, X, YY, PP, BETA)
  im <- dg21_im(X, YY, PP, BETA)
  As <- if (p == 1L) fx$A else ebrahim.gof:::.proj_weight(base::scale(X[, apply(X, 2, stats::sd) > 0, drop = FALSE]))
  TP <- TPS <- RST <- hbv <- rep(Inf, B + 1L)
  for (b in seq_len(B + 1L)) {
    if (!is.finite(cp$RQ[b])) next
    r <- YY[, b] - PP[, b]; w <- PP[, b] * (1 - PP[, b]); eta <- drop(X1 %*% BETA[, b])
    Mi <- solve(crossprod(X1 * w, X1))
    TP[b] <- ebrahim.gof:::.proj_stat(r, fx$A); TPS[b] <- if (p == 1L) TP[b] else ebrahim.gof:::.proj_stat(r, As)
    Zst <- cbind(0.5 * eta^2 * (eta >= 0), -0.5 * eta^2 * (eta < 0))
    sv <- eff_SV(fx$Fq, r, w, X1, Mi); fq <- rao_of(sv$S, sv$V)
    sv <- eff_SV(Zst, r, w, X1, Mi); st <- rao_of(sv$S, sv$V)
    sv <- eff_SV(cbind(fx$Fq, Zst), r, w, X1, Mi); fqs <- rao_of(sv$S, sv$V)
    RST[b] <- st[["R"]]
    hbv[b] <- dg21_rowlse(matrix(c(logbf_gprior(st[["R"]], st[["df"]]), logbf_gprior(fq[["R"]], fq[["df"]]),
                                   logbf_gprior(fqs[["R"]], fqs[["df"]])), 1)) - log(3)
  }
  pre <- dg2_prep(X); TE <- rep(Inf, B + 1L)
  okf <- which(is.finite(cp$RQ))
  FF <- lapply(okf, function(b) tryCatch(dg2_fit(pre, YY[, b], PP[, b], BETA[, b]), error = function(e) NULL))
  good <- !vapply(FF, is.null, TRUE)
  if (any(good)) TE[okf[good]] <- rowMeans(sapply(NETS, function(nt) dg2_forward(nt, FF[good])))
  d <- dg21_gate_input(X)
  pens <- lapply(GATES, dg21_gate_pen, d = d); pbar <- Reduce(`+`, pens) / length(pens)
  dpen <- c(list(DG21G = pbar), stats::setNames(pens, paste0("DG21G_s", GSEEDS)))
  a <- dg21_arms(cp$L, cp$RQ, d_pen = dpen, m = fx$m, n = n, im = im, fqdf = cp$fqdf)
  a["PROJ"] <- dg21_boot_p(TP); a["PROJs"] <- dg21_boot_p(TPS); a["HB"] <- dg21_boot_p(hbv); a["ST"] <- dg21_boot_p(RST)
  a["DG2ENS"] <- dg21_boot_p(TE); a["MINPNF"] <- dg21_wminp_p(cbind(TE, cp$RQ), c(.5, .5))
  ## ---- end of the dg21_run.R part ----
  ## FQ's Rao statistic on all 1,000 fits, with dg21_components' code (eff_SV(fx$Fq) / rao_of); on fits 1-200 it
  ## must equal cp$RQ exactly (asserted on every data set)
  Rall <- rep(Inf, BB + 1L)
  for (b in seq_len(BB + 1L)) {
    if (is.na(PA[1, b]) || !all(is.finite(BA[, b]))) next
    w <- PA[, b] * (1 - PA[, b])
    Mi <- tryCatch(solve(crossprod(X1 * w, X1)), error = function(e) NULL); if (is.null(Mi)) next
    r <- YA[, b] - PA[, b]; sv <- eff_SV(fx$Fq, r, w, X1, Mi); Rall[b] <- rao_of(sv$S, sv$V)[["R"]]
  }
  Rall[!is.finite(Rall)] <- Inf
  RQc <- cp$RQ; RQc[!is.finite(RQc)] <- Inf
  if (!identical(Rall[c200], RQc)) stop("R on fits 1-200 differs from cp$RQ")
  grp <- p6_groups(X); r_share <- p6_share(grp); ra_on <- r_share >= 0.5
  TFall <- NULL
  p999 <- dg21_boot_p(Rall)
  if (ra_on) {
    TFall <- rep(Inf, BB + 1L)
    for (b in which(is.finite(Rall))) TFall[b] <- p6_farrington(grp, YA[, b], pmin(pmax(PA[, b], 1e-6), 1 - 1e-6))[["Z"]]
    pra <- p6_ra_minp(Rall, TFall)
  } else pra <- p999
  if (!ra_on) stopifnot(identical(pra, p999))
  ## published tests on the observed fit (p6_run.R)
  dd <- as.data.frame(X); names(dd) <- paste0("v", seq_len(p)); dd$y <- y
  g0 <- suppressWarnings(stats::glm(y ~ ., data = dd, family = stats::binomial()))
  ctx <- keep_rng(tryCatch(suppressWarnings(ebrahim.gof:::.gof_context(g0, NULL, NULL, G = 10L)), error = function(e) NULL))
  pget <- function(f, cx) tryCatch(as.numeric(f(cx)$p_value), error = function(e) NA_real_)
  pub <- c(Stukel = tryCatch(stukel_pub(g0), error = function(e) NA_real_), HL = pget(ebrahim.gof:::gof_hl, ctx),
           LC = tryCatch(unname(lc_fast(y, f0$fitted.values, X1, lapply(seq_len(p), function(q) X[, q]))["p"]), error = function(e) NA_real_),
           Copas = pget(ebrahim.gof:::gof_copas, ctx), Osius = pget(ebrahim.gof:::gof_osius, ctx))
  out <- list(dseed = dseed, events = sum(y), p_cov = p, poly = poly, shape = shape, fam = fam, n = n, n_fail = sum(!is.finite(cp$RQ)),
              pv = c(a[PARMS], pub[PUBS], FQ999 = p999, RAFQ999 = pra), pbar = pbar, fqdf = cp$fqdf, r = r_share, on = as.integer(ra_on),
              n_fail999 = sum(!is.finite(Rall)), Rall = Rall, TFall = TFall, t = proc.time()[["elapsed"]] - t0)
  if (check) {                                                           # smoke: R on fits 1-200 is cp$RQ; refits 1-199 = a B = 199 run
    tb2 <- bseed_fun(); Y2 <- matrix(NA_real_, n, B)
    for (b in seq_len(B)) Y2[, b] <- stats::rbinom(n, 1L, f0$fitted.values)
    out$check <- c(R200_equals_RQ = identical(Rall[c200], RQc),
                   refits_equal_B199 = identical(Y2, unname(YA[, 2:(B + 1L)])))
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
    o <- tryCatch(one_set(j, i), error = function(e) e)
    if (inherits(o, "error")) {
      msg <- gsub("[,\n\r\"]", " ", conditionMessage(o))
      row <- c(j$bench, j$cell, j$family, j$n, j$kind, j$ci, j$C, i, rep(NA, 6), 1, rep(NA, length(PARMS) + length(PUBS) + length(NEWP) + 7 + 5), msg)
    } else {
      stl <- if (file.exists(sfile)) readRDS(sfile) else list()           # float64 R (and Farrington Z) first
      stl[[as.character(i)]] <- list(rep = i, dseed = o$dseed, R = o$Rall, TF = o$TFall)
      tmp <- paste0(sfile, ".tmp"); saveRDS(stl, tmp); file.rename(tmp, sfile)
      row <- c(j$bench, j$cell, gsub(",", ";", o$fam), o$n, j$kind, j$ci, j$C, i, o$dseed, o$events, o$p_cov, o$poly, gsub(",", ";", o$shape),
               o$n_fail, 0, sprintf("%.6g", o$pv), sprintf("%.6g", o$pbar), o$fqdf, sprintf("%.4f", o$r), o$on, o$n_fail999, sprintf("%.2f", o$t), "")
    }
    stopifnot(length(row) == length(COLS))
    cat(paste(row, collapse = ","), "\n", sep = "", file = j$file, append = TRUE)
  }
  j$file
}

## ---------------- smoke ----------------
if (MODE == "smoke") {
  worker_init()
  ## DG2.1 data sets (base 3,101,000) whose rows are stored: every DG2.1 arm must reproduce them exactly
  D21 <- file.path(HERE, "results", "dg21", "rows")
  cases <- list(list(S = 1L, n = 50L, kind = 0L, ci = 0L, i = 1001L), list(S = 3L, n = 50L, kind = 2L, ci = 2L, i = 1L),
                list(S = 2L, n = 100L, kind = 2L, ci = 5L, i = 3L), list(S = 4L, n = 500L, kind = 0L, ci = 0L, i = 1002L))
  allok <- TRUE
  for (cs in cases) {
    j <- list(bench = "liu", cell = paste0("S", cs$S), family = paste0("S", cs$S), S = cs$S, n = cs$n, kind = cs$kind, ci = cs$ci, C = CS[max(cs$ci, 1)] * (cs$kind > 0))
    o <- one_set(j, cs$i, base = 3101000L, check = TRUE)
    f <- file.path(D21, sprintf("liu_S%d_n%03d_k%d_c%d_r%04d.csv", cs$S, cs$n, cs$kind, cs$ci, 1L + 10L * ((cs$i - (if (cs$kind == 0) 1001L else 1L)) %/% 10L) + (if (cs$kind == 0) 1000L else 0L)))
    old <- utils::read.csv(f); old <- old[old$rep == cs$i, ]
    new <- sprintf("%.6g", o$pv[PARMS]); ref <- sprintf("%.6g", unlist(old[paste0("p_", PARMS)]))
    same <- identical(new, ref) && old$dseed == o$dseed
    allok <- allok && same && all(o$check) && (o$on == 1L || identical(o$pv[["RAFQ999"]], o$pv[["FQ999"]]))
    cat(sprintf("S%d n=%d kind=%d ci=%d i=%d | DG2.1 arms equal stored row: %s | R(1-200) = cp$RQ: %s | refits 1-199 = B=199 run: %s | r=%.2f on=%d |",
                cs$S, cs$n, cs$kind, cs$ci, cs$i, same, o$check[["R200_equals_RQ"]], o$check[["refits_equal_B199"]], o$r, o$on),
        sprintf("FQ %.3f FQ999 %.4f RAFQ999 %.4f FQ_chi2 %.4f | pubs %s | fails %d/%d | %.1f s\n", o$pv[["FQ"]], o$pv[["FQ999"]], o$pv[["RAFQ999"]],
                o$pv[["FQ_chi2"]], paste(sprintf("%.3f", o$pv[PUBS]), collapse = " "), o$n_fail, o$n_fail999, o$t))
    if (!same) print(rbind(new = new, stored = ref))
  }
  cat(if (allok) "SMOKE PASS\n" else "SMOKE FAIL\n")
  quit(save = "no", status = if (allok) 0 else 1)
}

todo <- Filter(function(j) length(setdiff(j$ids, done_reps(j$file))) > 0, jobs)
todo <- todo[order(-vapply(todo, function(j) j$n, 1))]
cat(sprintf("P8 Liu %s | %d data sets in %d chunks | %d to do | %d workers | %s\n", MODE, sum(lengths(lapply(jobs, `[[`, "ids"))),
            length(jobs), length(todo), NW, format(Sys.time()))); flush.console()
if (length(todo)) {
  t0 <- Sys.time(); cl <- parallel::makeCluster(min(NW, length(todo)))
  parallel::clusterExport(cl, c("COLS", "PARMS", "PUBS", "NEWP", "GSEEDS", "HERE", "PAP", "WDIR", "STATD", "LIU_BASE", "BB", "done_reps", "one_set"))
  invisible(parallel::clusterCall(cl, worker_init))
  res <- parallel::parLapplyLB(cl, todo, function(j, rc) tryCatch(rc(j), error = function(e) paste("FAILED:", conditionMessage(e))),
                               rc = run_chunk, chunk.size = 1L)
  parallel::stopCluster(cl); bad <- grep("^FAILED", unlist(res), value = TRUE)
  cat(sprintf("wall %.1f min | failed chunks %d | %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), length(bad), format(Sys.time())))
  if (length(bad)) cat(head(bad, 20), sep = "\n")
}
R <- do.call(rbind, lapply(Filter(file.exists, vapply(jobs, `[[`, "", "file")), utils::read.csv))
cat(sprintf("rows on disk: %d of %d | rows with fail = 1: %d\n", if (is.null(R)) 0L else nrow(R), sum(lengths(lapply(jobs, `[[`, "ids"))),
            if (is.null(R)) 0L else sum(R$fail == 1, na.rm = TRUE)))
if (!is.null(R) && MODE == "time") {
  print(R[, c("cell", "n", "kind", "ci", "rep", "fail", "p_FQ", "p_FQ999", "p_RAFQ999", "p_FQ_chi2", "ra_on", "n_fail999", "t_total", "error")])
  tn <- tapply(R$t_total, R$n, mean); cnt <- c(`50` = 4 * (400 + 800), `100` = 4 * (400 + 800), `500` = 4 * (400 + 800))
  cat(sprintf("mean seconds per data set: %s\nprojected Part L wall time on %d workers: %.2f h\n",
              paste(sprintf("n=%s %.1f", names(tn), tn), collapse = "; "), NW, sum(tn[names(cnt)] * cnt) / NW / 3600))
}
