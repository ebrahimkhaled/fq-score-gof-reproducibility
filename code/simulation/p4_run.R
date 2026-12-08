# p4_run.R -- harness for the next two benchmarks: Canary et al. (2015) and the plasmode benchmark (31_..._SPEC.md).
# PREPARED, NOT RUN: the decision rule is written before any of these data sets is scored. Modes "fp" and
# "time" touch only the fingerprint seeds and one data set per benchmark.
#
# Arms on ONE shared set of B = 199 plain-glm refits per data set (a failed refit scores +Inf;
# p = (1 + #{replicate >= observed}) / (B + 1)):
#   FQ, ST, FQS, HB        p2_run.R definitions (features from the BASE covariates, residualised on the fitted design)
#   PROJ, PROJ-s           projection.gof() statistic on the fitted design's non-intercept columns (package behaviour),
#                          raw and standardised
#   MK-h, MK-eq, GP-bank, MK-QP (log(0.5 BF_Q + 0.5 BF_P))   p3_run.R definitions (components I, Q, P, F1-F5; bank atoms on every pair of BASE covariates,
#                          200 atoms per family and pair when there are more than 3 pairs, P3's D10 rule)
#   MINP-NF                bootstrap min-p of NET and FQ (Amendment A of 36_P4_PLAN.md); NA without the hook
#   NET (hook)             if code/p4_net_hook.R exists and defines NET_STAT(X, y, fit) -> one number (larger = more misfit),
#                          it is evaluated on the observed fit and on every refit and bootstrap-calibrated like the others.
#                          X = fitted design without intercept, fit = list(coefficients, fitted.values).
#   HL, Stukel, le Cessie, Copas   published forms, on the observed fit only (as P2)
#
# Design matrices.
#   Canary: the fitted model is fit_formula from canary_cells.csv, which can contain derived columns (x1^2, x1:x2); the
#           fitted design X = model.matrix(fit_formula) without intercept; BASE covariates = make_canary()$x.
#   Plasmode: fitted design = BASE covariates = the stored covariate subset (main effects).
#
# Seeds (RNGkind("L'Ecuyer-CMRG") before every set.seed).
#   Canary data:  2,500,000 + 100,000 (nidx - 1) + 2,000 (row - 1) + rep, nidx = 1..4 for n = 50, 100, 200, 500, rep <= 2,000.
#                 Range 2.50e6-2.85e6. 30_THIRD_BENCHMARK_READY.md suggested 2.3e6 + 1e5 nidx + 1e3 row + rep, which
#                 (i) overlaps rows once rep > 1,000 (2,000 nulls are planned) and (ii) reuses the P2 Hosmer seeds
#                 (2.2e6-2.43e6). This rule avoids both and the Canary fingerprint seeds (2.30e6-2.33e6). PROPOSED.
#   Canary bootstrap: data seed + 1,750,000,000 (1.7525e9-1.7529e9; not declared in the spec; PROPOSED, free of every
#                 stored stream).
#   Plasmode: the spec's streams (data 60e6 + 1e7 s + 1e6 nidx + 1e5 fam + rep; departure + 1e9; bootstrap + 1.25e9).
#
# Usage: Rscript p4_run.R <fp|time|main> [workers] [canary null reps] [canary power reps] [plasmode null reps] [plasmode family reps]
args <- commandArgs(TRUE)
MODE <- if (length(args) >= 1) args[1] else stop("mode?")
NW   <- if (length(args) >= 2) as.integer(args[2]) else 20L
CNR  <- if (length(args) >= 3) as.integer(args[3]) else 500L
CPR  <- if (length(args) >= 4) as.integer(args[4]) else 1000L
PNR  <- if (length(args) >= 5) as.integer(args[5]) else 500L
PFR  <- if (length(args) >= 6) as.integer(args[6]) else 200L
## Canary sample sizes to run (36 launch addendum cut 3 drops 200); the seed index nidx always comes from 50/100/200/500
CN_RUN <- if (length(args) >= 7) as.integer(strsplit(args[7], ",")[[1]]) else c(50L, 100L, 200L, 500L)
HERE <- normalizePath(".")   # run every script from the archive root
PAP  <- HERE   # earlier project folder; its two shared files are now in code/common
P4   <- file.path(HERE, "results", "p4")
ROWD <- file.path(P4, if (MODE == "time") "rows_time" else "rows"); dir.create(ROWD, showWarnings = FALSE, recursive = TRUE)
STATD <- if (MODE == "time") file.path(HERE, "results", "p4", "stats", "check_time") else file.path(HERE, "results", "p4", "stats")
dir.create(STATD, showWarnings = FALSE, recursive = TRUE)
COLS <- c("bench", "cell", "family", "n", "kind", "rep", "dseed", "events", "n_fail",
          "p_fq", "fq_df", "p_st", "p_fqs", "p_hb", "p_proj", "p_projs", "p_mkh", "p_mkeq", "p_gpbank", "p_mkqp", "p_net", "p_minpnf",
          "p_hl", "p_stukel", "p_lc", "p_copas",
          "set", "stratum", "dep_rank", "t_target", "lambda", "redraws", "dep_redraws", "t_total", "t_proj", "t_build")
CH <- if (MODE == "time") 1L else 10L
source(file.path(HERE, "code", "designs", "canary_design.R"))
CELLS <- utils::read.csv(file.path(HERE, "code", "designs", "canary_cells.csv"), stringsAsFactors = FALSE)

## ---------------- Canary fingerprints first ----------------
FP <- utils::read.csv(file.path(HERE, "code", "designs", "canary_fingerprints.csv"), stringsAsFactors = FALSE)
fp_ok <- vapply(seq_len(nrow(FP)), function(k) {
  d <- make_canary(FP$cell_id[k], FP$n[k], FP$seed[k])
  sum(d$y) == FP$sum_y[k] && abs(sum(as.matrix(d$x)) - as.numeric(FP$sum_x[k])) < 1e-4
}, TRUE)
cat(sprintf("Canary fingerprints reproduced: %d of %d\n", sum(fp_ok), nrow(FP)))
if (!all(fp_ok)) stop("make_canary() does not reproduce canary_fingerprints.csv")
if (MODE == "fp") quit(save = "no")

## ---------------- jobs ----------------
TRUTH_F <- file.path(HERE, "results", "plasmode", "truth.rds")
TRUTH <- readRDS(TRUTH_F)
jobs <- list(); addjob <- function(j) jobs[[length(jobs) + 1]] <<- j
chunk <- function(base, reps) for (ch in split(reps, ceiling(seq_along(reps) / CH)))
  addjob(c(base, list(ids = ch, file = file.path(ROWD, sprintf("%s_%s_n%03d_r%04d.csv", base$bench, base$cell, base$n, ch[1])))))
NS_C <- c(50L, 100L, 200L, 500L)
if (MODE == "time") {
  chunk(list(bench = "canary", cell = "C10_null", family = "null", row = match("C10_null", CELLS$cell_id), n = 500L, nidx = 4L, kind = 0L), 1L)
  chunk(list(bench = "canary", cell = "C12_pow", family = CELLS$family[CELLS$cell_id == "C12_pow"], row = match("C12_pow", CELLS$cell_id), n = 500L, nidx = 4L, kind = 1L), 1L)
  chunk(list(bench = "plasmode", cell = "s16_QUAD", family = "QUAD", s = 16L, n = 500L, fam = 1L, kind = 1L), 1L)
  chunk(list(bench = "plasmode", cell = "s16_NULL", family = "NULL", s = 16L, n = 500L, fam = 0L, kind = 0L), 1L)
  ## smaller n, for the per-n timing (the largest p available at each n)
  for (n in c(50L, 100L, 200L))
    chunk(list(bench = "canary", cell = "C10_null", family = "null", row = match("C10_null", CELLS$cell_id), n = n, nidx = match(n, NS_C), kind = 0L), 1L)
  chunk(list(bench = "plasmode", cell = "s9_NULL", family = "NULL", s = 9L, n = 50L, fam = 0L, kind = 0L), 1L)
  chunk(list(bench = "plasmode", cell = "s9_NULL", family = "NULL", s = 9L, n = 100L, fam = 0L, kind = 0L), 1L)
} else if (MODE == "main") {
  for (r in seq_len(nrow(CELLS))) for (n in intersect(NS_C, CN_RUN)) {
    nul <- CELLS$family[r] == "null"
    chunk(list(bench = "canary", cell = CELLS$cell_id[r], family = CELLS$family[r], row = r, n = n, nidx = match(n, NS_C),
               kind = if (nul) 0L else 1L), seq_len(if (nul) CNR else CPR))
  }
  for (t in TRUTH) for (fam in 0:6)
    chunk(list(bench = "plasmode", cell = sprintf("s%d_%s", t$s, c("NULL", "QUAD", "SAT", "THR", "VSH", "BM", "LINK")[fam + 1]),
               family = c("NULL", "QUAD", "SAT", "THR", "VSH", "BM", "LINK")[fam + 1], s = t$s, n = t$n, fam = fam,
               kind = as.integer(fam > 0)), seq_len(if (fam == 0) PNR else PFR))
} else stop("unknown mode")
done_reps <- function(f) {
  if (!file.exists(f)) return(integer(0)); L <- readLines(f, warn = FALSE); if (length(L) <= 1) return(integer(0))
  ok <- c(TRUE, lengths(regmatches(L[-1], gregexpr(",", L[-1]))) == length(COLS) - 1L); if (!all(ok)) writeLines(L[ok], f)
  if (sum(ok) <= 1) return(integer(0)); utils::read.csv(f)$rep
}
todo <- Filter(function(j) length(setdiff(j$ids, done_reps(j$file))) > 0, jobs)
todo <- todo[order(-vapply(todo, function(j) j$n, 1))]
cat(sprintf("P4 %s | %d data sets in %d chunks | %d to do | %d workers | %s\n", MODE, sum(lengths(lapply(jobs, `[[`, "ids"))),
            length(jobs), length(todo), NW, format(Sys.time()))); flush.console()

worker_init <- function() {
  source(file.path(HERE, "code", "common", "tier3_common.R"))        # keep_rng, seed_at
  source(file.path(HERE, "code", "designs", "canary_design.R")); source(file.path(HERE, "code", "designs", "plasmode_design.R"))
  source(file.path(HERE, "code", "common", "s3_common.R")); source(file.path(HERE, "code", "common", "p3_common.R"))
  suppressMessages({ library(ebrahim.gof); library(statmod) })
  src <- readLines(file.path(HERE, "code", "common", "lecessie_algebraic.R"))
  a <- grep("^lc_fast <- function", src); b <- a - 1 + grep("^}", src[a:length(src)])[1]
  eval(parse(text = src[a:b]), envir = globalenv())
  BANK <<- readRDS(file.path(HERE, "results", "s3", "bank.rds")); SUB <<- readRDS(file.path(HERE, "results", "p3", "d10_atom_subsample.rds"))
  TRUTH <<- readRDS(file.path(HERE, "results", "plasmode", "truth.rds"))
  CELLS <<- utils::read.csv(file.path(HERE, "code", "designs", "canary_cells.csv"), stringsAsFactors = FALSE)
  hook <- file.path(HERE, "code", "common", "p4_net_hook.R")
  NET_STAT <<- NULL; if (file.exists(hook)) source(hook)          # must define NET_STAT(X, y, fit)
  NULL
}

run_chunk <- function(j) {
  B <- 199L; FAM <- c("F1", "F2", "F3", "F4", "F5"); LAMH <- c(6.25, 12.25, 20.25)
  bootp <- function(s) { s[is.na(s)] <- Inf; (1 + sum(s[-1] >= s[1])) / length(s) }
  ## MINP-NF (36_P4_PLAN.md Amendment A), built as p2_run.R's MINP: each draw's p-values from the OTHER B draws,
  ## the minimum over the two arms, and the observed minimum ranked among the replicates' minima
  minp2 <- function(t1, t2) {
    Tm <- cbind(t1, t2); Tm[is.na(Tm)] <- Inf; Bn <- nrow(Tm) - 1L
    pm <- sapply(1:2, function(k) { v <- Tm[, k]; vapply(seq_along(v), function(b) (1 + sum(v[-b] >= v[b])) / Bn, 0) })
    pmn <- apply(pm, 1, min); (1 + sum(pmn[-1] <= pmn[1])) / (Bn + 1)
  }
  hb_logbf <- function(R, d) { if (d == 0) return(0); s2 <- LAMH / d; v <- -d / 2 * log(1 + s2) + s2 * R / (2 * (1 + s2)); lse(v) - log(3) }
  stukel_pub <- function(fit) {                       # theory/tier3/30_run_C.R, verbatim
    ph <- as.numeric(stats::fitted(fit)); g <- stats::qlogis(ph)
    Z <- cbind(0.5 * g^2 * (ph >= 0.5), -0.5 * g^2 * (ph < 0.5))
    z <- suppressWarnings(as.numeric(statmod::glm.scoretest(fit, Z)))
    ok <- is.finite(z) & apply(Z, 2, function(v) any(v != 0)); z[!ok] <- NA
    fb <- if (all(ok)) 0L else if (any(ok)) 1L else 2L
    if (fb == 0L) stats::pchisq(sum(z^2), 2, lower.tail = FALSE) else if (fb == 1L) stats::pchisq(z[ok]^2, 1, lower.tail = FALSE) else NA
  }
  battery <- function(fit) {
    before <- .Random.seed
    r <- keep_rng(tryCatch({ rr <- as.data.frame(suppressWarnings(suppressMessages(ebrahim.gof::run.all.gof(fit,
           tests = c("HL", "Copas-RSS"), include_slow = FALSE, install = "no"))))
      stats::setNames(rr$p_value[match(c("HL", "Copas-RSS"), rr$Test)], c("hl", "copas")) }, error = function(e) c(hl = NA, copas = NA)))
    if (!identical(before, .Random.seed)) stop("run.all.gof moved the RNG stream")
    r
  }
  done <- done_reps(j$file)
  if (!file.exists(j$file) || !length(done)) writeLines(paste(COLS, collapse = ","), j$file)
  for (i in j$ids) {
    if (i %in% done) next
    t0 <- proc.time()[["elapsed"]]
    meta <- list(set = NA, stratum = NA, dep_rank = NA, t = NA, lambda = NA, redraws = NA, dep_redraws = NA)
    if (j$bench == "canary") {
      dseed <- 2500000L + 100000L * (j$nidx - 1L) + 2000L * (j$row - 1L) + i
      d <- make_canary(j$cell, j$n, dseed); Xb <- as.matrix(d$x); y <- d$y
      mm <- stats::model.matrix(d$fit_formula, data = cbind(d$x, y = y)); Xm <- mm[, -1, drop = FALSE]
      bseed <- dseed + 1750000000L
    } else {
      ## A data set the generator cannot produce (20 separated redraws) gets an NA row with n_fail = -1 and the chunk
      ## goes on; before 2 Dec the error aborted the rest of the chunk (36 Amendment D). No test is computed on it.
      mp <- tryCatch(make_plasmode(TRUTH, j$s, j$n, j$fam, i), error = function(e) e)
      if (inherits(mp, "error")) {
        cat(paste(c(j$bench, j$cell, gsub(",", ";", j$family), j$n, j$kind, i, NA, NA, -1, rep(NA, length(COLS) - 9)), collapse = ","), "\n",
            sep = "", file = j$file, append = TRUE); next
      }
      if (is.null(mp)) { cat(paste(c(j$bench, j$cell, gsub(",", ";", j$family), j$n, j$kind, i, rep(NA, length(COLS) - 6)), collapse = ","), "\n", sep = "", file = j$file, append = TRUE); next }
      Xb <- Xm <- unname(mp$X); y <- mp$y; dseed <- mp$info$dseed; bseed <- dseed + 1250000000L
      meta <- list(set = mp$info$set, stratum = mp$info$stratum, dep_rank = mp$info$dep_rank, t = mp$info$t, lambda = mp$info$lambda,
                   redraws = mp$info$redraws, dep_redraws = mp$info$dep_redraws)
    }
    n <- nrow(Xm); p <- ncol(Xm); pb <- ncol(Xb); X1 <- cbind(1, Xm)
    fit_once <- function(yy) tryCatch(suppressWarnings(stats::glm.fit(X1, yy, family = stats::binomial())), error = function(e) NULL)
    f0 <- fit_once(y)
    RNGkind("L'Ecuyer-CMRG"); set.seed(bseed)
    YY <- matrix(NA_real_, n, B + 1L); PP <- YY; BETA <- matrix(NA_real_, p + 1L, B + 1L)
    YY[, 1] <- y; PP[, 1] <- f0$fitted.values; BETA[, 1] <- f0$coefficients
    for (b in seq_len(B)) {
      yb <- stats::rbinom(n, 1L, f0$fitted.values); fb <- fit_once(yb)
      if (!is.null(fb)) { YY[, b + 1L] <- yb; PP[, b + 1L] <- fb$fitted.values; BETA[, b + 1L] <- fb$coefficients }
    }
    ok <- !is.na(PP[1, ]) & apply(BETA, 2, function(v) all(is.finite(v)))
    Mi <- vector("list", B + 1L)
    for (b in which(ok)) { m <- tryCatch(solve(crossprod(X1 * (PP[, b] * (1 - PP[, b])), X1)), error = function(e) NULL)
      if (is.null(m)) ok[b] <- FALSE else Mi[[b]] <- m }
    ## fixed pieces (X only)
    tb0 <- proc.time()[["elapsed"]]
    nb <- which(apply(Xb, 2, function(v) length(unique(v)) > 2))
    Fq <- cbind(if (length(nb)) Xb[, nb, drop = FALSE]^2 else NULL,
                if (pb >= 2) { PRq <- utils::combn(pb, 2); do.call(cbind, lapply(seq_len(ncol(PRq)), function(q) Xb[, PRq[1, q]] * Xb[, PRq[2, q]])) } else NULL)
    Fq <- scale(Fq); Fq <- Fq[, colSums(is.finite(Fq)) == n, drop = FALSE]
    tp0 <- proc.time()[["elapsed"]]
    A <- ebrahim.gof:::.proj_weight(Xm)
    Xs <- Xm[, apply(Xm, 2, stats::sd) > 0, drop = FALSE]; As <- if (p == 1L) A else ebrahim.gof:::.proj_weight(base::scale(Xs))
    t_proj <- proc.time()[["elapsed"]] - tp0
    lrP <- lowrank(A)
    Zs <- scale(Xb); U <- apply(Xb, 2, function(v) (rank(v) - 0.5) / n)
    PRS <- if (pb == 1L) matrix(c(1L, 1L), 2, 1) else utils::combn(pb, 2)
    bank <- BANK
    if (ncol(PRS) > 3L) { bank$F1 <- bank$F1[SUB[[1]]]; for (k in 2:5) bank[[FAM[k]]] <- bank[[FAM[k]]][SUB[[k]], ] }
    sizes <- c(length(bank$F1), vapply(FAM[-1], function(f) nrow(bank[[f]]), 0L)); idx <- split(seq_len(sum(sizes)), rep(1:5, sizes))
    atoms <- lapply(1:5, function(k) list())
    for (q in seq_len(ncol(PRS))) {
      Fall <- eval_bank(bank, Zs[, PRS[1, q]], Zs[, PRS[2, q]], U[, PRS[1, q]], U[, PRS[2, q]])
      for (k in 1:5) atoms[[k]][[q]] <- Fall[, idx[[k]], drop = FALSE]
    }
    lrF <- lapply(atoms, function(a) { K <- bank_family_kernel(a); if (is.null(K)) list(Phi = matrix(0, n, 0), m = 0L) else lowrank(K) }); rm(atoms)
    t_build <- proc.time()[["elapsed"]] - tb0
    ## per fit
    TFQ <- TST <- TFQS <- THB <- TP <- TPS <- TNET <- rep(NA_real_, B + 1L); fqdf <- NA
    LB <- matrix(NA_real_, B + 1L, 8, dimnames = list(NULL, c("I", "Q", "P", FAM)))
    for (b in which(ok)) {
      r <- YY[, b] - PP[, b]; w <- PP[, b] * (1 - PP[, b]); eta <- drop(X1 %*% BETA[, b])
      tq <- proc.time()[["elapsed"]]; TP[b] <- ebrahim.gof:::.proj_stat(r, A); TPS[b] <- if (p == 1L) TP[b] else ebrahim.gof:::.proj_stat(r, As)
      t_proj <- t_proj + proc.time()[["elapsed"]] - tq
      Zst <- cbind(0.5 * eta^2 * (eta >= 0), -0.5 * eta^2 * (eta < 0))
      sv <- eff_SV(Fq, r, w, X1, Mi[[b]]); fq <- rao_of(sv$S, sv$V)
      sv <- eff_SV(Zst, r, w, X1, Mi[[b]]); st <- rao_of(sv$S, sv$V)
      sv <- eff_SV(cbind(Fq, Zst), r, w, X1, Mi[[b]]); fqs <- rao_of(sv$S, sv$V)
      TFQ[b] <- fq[["R"]]; TST[b] <- st[["R"]]; TFQS[b] <- fqs[["R"]]
      if (b == 1L) fqdf <- fq[["df"]]
      THB[b] <- lse(c(hb_logbf(st[["R"]], st[["df"]]), hb_logbf(fq[["R"]], fq[["df"]]), hb_logbf(fqs[["R"]], fqs[["df"]]))) - log(3)
      LB[b, "I"] <- logbf_gprior(st[["R"]], st[["df"]]); LB[b, "Q"] <- logbf_gprior(fq[["R"]], fq[["df"]])
      sv <- eff_SV(lrP$Phi, r, w, X1, Mi[[b]]); LB[b, "P"] <- logbf_kernel(sv$S, sv$V)
      for (k in 1:5) LB[b, FAM[k]] <- if (lrF[[k]]$m > 0) { sv <- eff_SV(lrF[[k]]$Phi, r, w, X1, Mi[[b]]); logbf_kernel(sv$S, sv$V) } else 0
      if (!is.null(NET_STAT)) TNET[b] <- tryCatch(as.numeric(NET_STAT(Xm, YY[, b], list(coefficients = BETA[, b], fitted.values = PP[, b]))),
                                                   error = function(e) NA_real_)
    }
    mix <- function(wts, cols) apply(LB[, cols, drop = FALSE], 1, function(v) if (anyNA(v)) NA else lse(log(wts) + v))
    TMKH <- mix(c(rep(1 / 6, 3), rep(1 / 10, 5)), colnames(LB)); TMKEQ <- mix(rep(1 / 8, 8), colnames(LB))
    TGPB <- mix(rep(1 / 5, 5), FAM); TMKQP <- mix(c(0.5, 0.5), c("Q", "P"))
    pv <- c(bootp(TFQ), fqdf, bootp(TST), bootp(TFQS), bootp(THB), bootp(TP), bootp(TPS),
            bootp(TMKH), bootp(TMKEQ), bootp(TGPB), bootp(TMKQP), if (is.null(NET_STAT)) NA else bootp(TNET),
            if (is.null(NET_STAT)) NA else minp2(TNET, TFQ))
    ## replicate statistics (36_P4_PLAN.md launch addendum): observed (row 1) + the B refits of every bootstrap arm and
    ## MK component; a refit failure is +Inf, as in the p-value rule. Stored as float32 bytes (writeBin size 4) in one
    ## RDS per chunk on drive D, rewritten after each data set so a crash loses nothing that the row file has.
    SM <- cbind(FQ = TFQ, ST = TST, FQS = TFQS, HB = THB, PROJ = TP, PROJs = TPS, MKh = TMKH, MKeq = TMKEQ,
                GPbank = TGPB, MKQP = TMKQP, NET = TNET, LB)
    SM[is.na(SM)] <- Inf
    sfile <- file.path(STATD, sub("csv$", "rds", basename(j$file)))
    stl <- if (file.exists(sfile)) readRDS(sfile) else list()
    stl[[as.character(i)]] <- list(rep = i, dseed = dseed, cols = colnames(SM), nrow = nrow(SM),
                                   f32 = writeBin(as.vector(SM), raw(), size = 4))
    saveRDS(stl, sfile)
    dd <- as.data.frame(Xm); names(dd) <- paste0("v", seq_len(p)); dd$y <- y
    g0 <- suppressWarnings(stats::glm(y ~ ., data = dd, family = stats::binomial()))
    bt <- battery(g0); p_st <- tryCatch(stukel_pub(g0), error = function(e) NA_real_)
    p_lc <- tryCatch(unname(lc_fast(y, f0$fitted.values, X1, lapply(seq_len(p), function(q) Xm[, q]))["p"]), error = function(e) NA_real_)
    row <- c(j$bench, j$cell, gsub(",", ";", j$family), j$n, j$kind, i, dseed, sum(y), sum(!ok), sprintf("%.6g", pv),
             sprintf("%.6g", c(bt[["hl"]], p_st, p_lc, bt[["copas"]])),
             meta$set, meta$stratum, meta$dep_rank, sprintf("%.6g", c(meta$t, meta$lambda)), meta$redraws, meta$dep_redraws,
             sprintf("%.2f", c(proc.time()[["elapsed"]] - t0, t_proj, t_build)))
    stopifnot(length(row) == length(COLS))
    cat(paste(row, collapse = ","), "\n", sep = "", file = j$file, append = TRUE)
  }
  j$file
}

if (length(todo)) {
  t0 <- Sys.time(); cl <- parallel::makeCluster(min(NW, length(todo)))
  parallel::clusterExport(cl, c("COLS", "HERE", "PAP", "STATD", "done_reps")); invisible(parallel::clusterCall(cl, worker_init))
  ## chunk.size = 1: hand out one job at a time. R's default for parLapplyLB is 2 x workers blocks, which on 2 Dec
  ## left the last ~90 slow plasmode n = 500 jobs queued on one worker while 19 sat idle (scheduling only; every data
  ## set's seeds are fixed by its cell and rep, so results do not change).
  res <- parallel::parLapplyLB(cl, todo, function(j, rc) tryCatch(rc(j), error = function(e) paste("FAILED:", conditionMessage(e))), rc = run_chunk,
                               chunk.size = 1L)
  parallel::stopCluster(cl); bad <- grep("^FAILED", unlist(res), value = TRUE)
  cat(sprintf("wall %.1f min | failed chunks %d | %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), length(bad), format(Sys.time())))
  if (length(bad)) cat(head(bad, 20), sep = "\n")
}
R <- do.call(rbind, lapply(Filter(file.exists, vapply(jobs, `[[`, "", "file")), utils::read.csv))
cat(sprintf("rows on disk: %d of %d\n", if (is.null(R)) 0L else nrow(R), sum(lengths(lapply(jobs, `[[`, "ids")))))
if (!is.null(R) && MODE == "time") print(R[, c("bench", "cell", "n", "p_fq", "fq_df", "p_proj", "p_projs", "p_mkh", "p_gpbank", "p_hl",
                                                "set", "t_target", "lambda", "t_total", "t_proj", "t_build")])
