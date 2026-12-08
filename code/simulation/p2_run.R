# p2_run.R -- P2: score-test structures against a RECOMPUTED projection test on Liu S1-S4 and Hosmer (1997).
# Plan and rule: 22_P2_PLAN.md (written before this code ran). One shared set of B = 199 plain-glm refits per data
# set for every bootstrap arm; a failed refit scores +Inf; p = (1 + #{replicate >= observed}) / (B + 1).
#
#   PROJ, PROJ-s   projection.gof() statistic (ebrahim.gof 3.1.0 internals), X raw / X standardised
#   FQ, ST, FQS    Rao statistics for the full-quadratic block, the Stukel index block, and both together
#   HB             hierarchical Bayes mixture over the nested blocks ST, FQ, FQS (equal weights)
#   MINP           min of the PROJ, FQ, ST bootstrap p-values, calibrated jointly
#   LRQ            likelihood-ratio version of FQ (exploratory)
#   HL, Stukel, le Cessie, Osius-Rojek, Copas   published rivals, on the observed fit only
#
# Liu reuses P1's data sets and P1's bootstrap stream (seed + 1.6e9, P1's tie-break draw first), so FQ and FQS
# (P1's FQL) must reproduce P1's stored p-values exactly: that is checked on every data set.
# Hosmer data come from make_hosmer97() (L'Ecuyer-CMRG); its bootstrap uses RNGkind("L'Ecuyer-CMRG") and
# set.seed(data seed + 1.65e9).
#
# Usage: Rscript p2_run.R <fp|time|main> [workers] [hosmer reps per alternative cell, default 500]
args <- commandArgs(TRUE)
MODE <- if (length(args) >= 1) args[1] else stop("mode?")
NW   <- if (length(args) >= 2) as.integer(args[2]) else 20L
HREP <- if (length(args) >= 3) as.integer(args[3]) else 500L
HERE <- normalizePath(".")   # run every script from the archive root
PAP  <- HERE   # earlier project folder; its two shared files are now in code/common
P2   <- file.path(HERE, "results", "p2")
ROWD <- file.path(P2, if (MODE == "time") "rows_time" else "rows"); dir.create(ROWD, showWarnings = FALSE, recursive = TRUE)
COLS <- c("bench", "cell", "family", "n", "kind", "ci", "C", "rep", "dseed", "events", "n_fail",
          "p_proj", "p_projs", "p_fq", "fq_df", "p_st", "st_df", "p_fqs", "fqs_df", "p_hb", "p_minp", "p_lrq",
          "p_hl", "p_stukel", "p_lc", "p_or", "p_copas", "liu_check", "t_total", "t_proj")
CH <- if (MODE == "time") 1L else 10L
source(file.path(HERE, "code", "designs", "hosmer97_design.R"))
CELLS <- utils::read.csv(file.path(HERE, "code", "designs", "hosmer97_cells.csv"), stringsAsFactors = FALSE)

## ---------------- fingerprint check of the Hosmer generator (runs before anything else) ----------------
FP <- utils::read.csv(file.path(HERE, "code", "designs", "hosmer97_fingerprints.csv"), stringsAsFactors = FALSE)
fp_ok <- vapply(seq_len(nrow(FP)), function(k) {
  d <- make_hosmer97(FP$cell_id[k], FP$n[k], FP$seed[k])
  ## five stored sums lost trailing digits in the CSV (e.g. 23.76373 for 23.7637300420): compare to the stored precision
  sum(d$y) == FP$sum_y[k] && abs(sum(as.matrix(d$x)) - as.numeric(FP$sum_x[k])) < 1e-4
}, TRUE)
cat(sprintf("Hosmer fingerprints reproduced: %d of %d\n", sum(fp_ok), nrow(FP)))
if (!all(fp_ok)) stop("make_hosmer97() does not reproduce hosmer97_fingerprints.csv")
if (MODE == "fp") quit(save = "no")

## ---------------- jobs ----------------
P1R <- do.call(rbind, lapply(list.files(file.path(HERE, "results", "p1", "rows"), "\\.csv$", full.names = TRUE), utils::read.csv))
P1R$key <- with(P1R, sprintf("%d_%d_%d_%d_%d", S, n, kind, ci, rep))
CS <- c(0, .25, .5, .75, 1)
jobs <- list(); addjob <- function(j) jobs[[length(jobs) + 1]] <<- j
liu_cell <- function(S, n, k, ci, reps) {
  keys <- sprintf("%d_%d_%d_%d_%d", S, n, k, ci, reps); st <- P1R[match(keys, P1R$key), ]
  if (anyNA(st$events)) stop("P1 row missing for S", S, " n", n, " ci", ci)
  for (ch in split(seq_along(reps), ceiling(seq_along(reps) / CH)))
    addjob(list(bench = "liu", cell = paste0("S", S), family = paste0("S", S), S = S, n = n, kind = k, ci = ci, C = CS[ci + (ci == 0)] * (ci > 0),
                ids = reps[ch], ev = st$events[ch], p1_fq = st$p_fq[ch], p1_fql = st$p_fql[ch],
                file = file.path(ROWD, sprintf("liu_S%d_n%03d_k%d_c%d_r%04d.csv", S, n, k, ci, reps[ch[1]]))))
}
hos_cell <- function(row, n, reps) {
  nidx <- match(n, c(50L, 100L, 500L))
  for (ch in split(reps, ceiling(seq_along(reps) / CH)))
    addjob(list(bench = "hosmer", cell = CELLS$cell_id[row], family = CELLS$family[row], row = row, nidx = nidx, n = n,
                kind = if (CELLS$family[row] == "null") 0L else 1L, ci = row, C = NA, ids = ch,
                file = file.path(ROWD, sprintf("hos_%s_n%03d_r%04d.csv", CELLS$cell_id[row], n, ch[1]))))
}
if (MODE == "time") {
  liu_cell(2L, 500L, 2L, 3L, 1L); hos_cell(match("NB_HH02", CELLS$cell_id), 500L, 1L); hos_cell(match("Q_J0.10", CELLS$cell_id), 500L, 1L)
} else if (MODE == "main") {
  for (S in 1:4) for (n in c(50L, 100L, 500L)) { liu_cell(S, n, 0L, 0L, 1000L + 1:200); for (ci in 2:5) liu_cell(S, n, 2L, ci, 1:200) }
  for (row in seq_len(nrow(CELLS))) for (n in c(50L, 100L, 500L))
    hos_cell(row, n, if (CELLS$family[row] == "null") 1:300 else seq_len(HREP))
} else stop("unknown mode")
done_reps <- function(f) {
  if (!file.exists(f)) return(integer(0)); L <- readLines(f, warn = FALSE); if (length(L) <= 1) return(integer(0))
  ok <- c(TRUE, lengths(regmatches(L[-1], gregexpr(",", L[-1]))) == length(COLS) - 1L); if (!all(ok)) writeLines(L[ok], f)
  if (sum(ok) <= 1) return(integer(0)); utils::read.csv(f)$rep
}
todo <- Filter(function(j) length(setdiff(j$ids, done_reps(j$file))) > 0, jobs)
todo <- todo[order(-vapply(todo, function(j) j$n, 1))]
cat(sprintf("P2 %s | %d data sets in %d chunks | %d to do | %d workers | Hosmer reps %d | %s\n", MODE,
            sum(lengths(lapply(jobs, `[[`, "ids"))), length(jobs), length(todo), NW, HREP, format(Sys.time()))); flush.console()

worker_init <- function() {
  source(file.path(HERE, "code", "common", "tier3_common.R"))      # gen_liu, liu_seed, seed_at, keep_rng
  source(file.path(HERE, "code", "designs", "hosmer97_design.R"))
  suppressMessages({ library(ebrahim.gof); library(statmod) })
  src <- readLines(file.path(HERE, "code", "common", "lecessie_algebraic.R"))   # lc_fast only, as theory/tier3/30_run_C.R loads it
  a <- grep("^lc_fast <- function", src); b <- a - 1 + grep("^}", src[a:length(src)])[1]
  eval(parse(text = src[a:b]), envir = globalenv())
  NULL
}

run_chunk <- function(j) {
  B <- 199L; LAM <- c(6.25, 12.25, 20.25)
  bootp <- function(s) { s[is.na(s)] <- Inf; (1 + sum(s[-1] >= s[1])) / length(s) }
  rao <- function(Z, r, w, X1, Mi) {
    C <- crossprod(X1 * w, Z); V <- crossprod(Z * w, Z) - crossprod(C, Mi %*% C)
    e <- eigen((V + t(V)) / 2, symmetric = TRUE); keep <- e$values > 1e-8 * max(e$values, 0) & e$values > 0
    if (!any(keep)) return(c(R = 0, df = 0))
    z <- crossprod(e$vectors[, keep, drop = FALSE], crossprod(Z, r)); c(R = sum(z^2 / e$values[keep]), df = sum(keep))
  }
  logbf <- function(R, d) {
    if (d == 0) return(0)
    s2 <- LAM / d; v <- -d / 2 * log(1 + s2) + s2 * R / (2 * (1 + s2)); m <- max(v); m + log(mean(exp(v - m)))
  }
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
           tests = c("HL", "Osius-Rojek", "Copas-RSS"), include_slow = FALSE, install = "no"))))
      stats::setNames(rr$p_value[match(c("HL", "Osius-Rojek", "Copas-RSS"), rr$Test)], c("hl", "or", "copas")) },
      error = function(e) c(hl = NA, or = NA, copas = NA)))
    if (!identical(before, .Random.seed)) stop("run.all.gof moved the RNG stream")
    r
  }
  done <- done_reps(j$file)
  if (!file.exists(j$file) || !length(done)) writeLines(paste(COLS, collapse = ","), j$file)
  for (ii in seq_along(j$ids)) {
    i <- j$ids[ii]; if (i %in% done) next
    t0 <- proc.time()[["elapsed"]]
    if (j$bench == "liu") {
      dseed <- liu_seed(101000L, j$S, j$kind, j$ci, i); seed_at(dseed); dat <- gen_liu(j$n, j$S, j$C)
      X <- as.matrix(dat[, setdiff(names(dat), "y"), drop = FALSE]); y <- dat$y
      if (sum(y) != j$ev[ii]) stop(sprintf("liu S%d n%d ci%d rep%d: events differ from P1", j$S, j$n, j$ci, i))
    } else {
      dseed <- 2100000L + 100000L * j$nidx + 1000L * j$row + i
      d <- make_hosmer97(j$cell, j$n, dseed); X <- as.matrix(d$x); y <- d$y
    }
    n <- nrow(X); p <- ncol(X); X1 <- cbind(1, X)
    na_row <- function() cat(paste(c(j$bench, j$cell, j$family, j$n, j$kind, j$ci, j$C, i, dseed, sum(y), rep(NA, length(COLS) - 10)),
                                   collapse = ","), "\n", sep = "", file = j$file, append = TRUE)
    if (length(unique(y)) < 2) { na_row(); next }
    fit_once <- function(yy) tryCatch(suppressWarnings(stats::glm.fit(X1, yy, family = stats::binomial())), error = function(e) NULL)
    f0 <- fit_once(y); if (is.null(f0)) { na_row(); next }
    ## the shared refits (Liu: P1's stream and its tie-break draw; Hosmer: L'Ecuyer-CMRG)
    if (j$bench == "liu") { seed_at(dseed + 1600000000L); tb <- if (any(apply(X, 2, anyDuplicated) > 0L)) sample.int(n) else NULL
    } else { RNGkind("L'Ecuyer-CMRG"); set.seed(dseed + 1650000000L) }
    YY <- matrix(NA_real_, n, B + 1L); PP <- YY; BETA <- matrix(NA_real_, p + 1L, B + 1L); DEV <- rep(NA_real_, B + 1L)
    YY[, 1] <- y; PP[, 1] <- f0$fitted.values; BETA[, 1] <- f0$coefficients; DEV[1] <- f0$deviance
    for (b in seq_len(B)) {
      yb <- stats::rbinom(n, 1L, f0$fitted.values); fb <- fit_once(yb)
      if (!is.null(fb)) { YY[, b + 1L] <- yb; PP[, b + 1L] <- fb$fitted.values; BETA[, b + 1L] <- fb$coefficients; DEV[b + 1L] <- fb$deviance }
    }
    ok <- !is.na(PP[1, ])
    Mi <- vector("list", B + 1L)
    for (b in which(ok)) { m <- tryCatch(solve(crossprod(X1 * (PP[, b] * (1 - PP[, b])), X1)), error = function(e) NULL)
      if (is.null(m)) ok[b] <- FALSE else Mi[[b]] <- m }
    nf <- sum(!ok)
    ## FQ features exactly as P1
    nb <- which(apply(X, 2, function(v) length(unique(v)) > 2))
    Fq <- cbind(if (length(nb)) X[, nb, drop = FALSE]^2 else NULL,
                if (p >= 2) do.call(cbind, lapply(seq_len(ncol(utils::combn(p, 2))), function(q) { pr <- utils::combn(p, 2)[, q]; X[, pr[1]] * X[, pr[2]] })) else NULL)
    Fq <- scale(Fq)
    tp0 <- proc.time()[["elapsed"]]
    A <- ebrahim.gof:::.proj_weight(X)
    Xs <- X[, apply(X, 2, stats::sd) > 0, drop = FALSE]
    As <- if (p == 1L) A else ebrahim.gof:::.proj_weight(base::scale(Xs))
    t_proj <- proc.time()[["elapsed"]] - tp0
    TP <- TPS <- TFQ <- TST <- TFQS <- THB <- TLR <- rep(NA_real_, B + 1L); dfs <- c(NA, NA, NA)
    for (b in which(ok)) {
      r <- YY[, b] - PP[, b]; w <- PP[, b] * (1 - PP[, b]); eta <- drop(X1 %*% BETA[, b])
      tq <- proc.time()[["elapsed"]]
      TP[b] <- ebrahim.gof:::.proj_stat(r, A); TPS[b] <- if (p == 1L) TP[b] else ebrahim.gof:::.proj_stat(r, As)
      t_proj <- t_proj + proc.time()[["elapsed"]] - tq
      Zst <- cbind(0.5 * eta^2 * (eta >= 0), -0.5 * eta^2 * (eta < 0))
      fq <- rao(Fq, r, w, X1, Mi[[b]]); st <- rao(Zst, r, w, X1, Mi[[b]]); fqs <- rao(cbind(Fq, Zst), r, w, X1, Mi[[b]])
      TFQ[b] <- fq[["R"]]; TST[b] <- st[["R"]]; TFQS[b] <- fqs[["R"]]
      if (b == 1L) dfs <- c(fq[["df"]], st[["df"]], fqs[["df"]])
      lb <- c(logbf(st[["R"]], st[["df"]]), logbf(fq[["R"]], fq[["df"]]), logbf(fqs[["R"]], fqs[["df"]]))
      m <- max(lb); THB[b] <- m + log(mean(exp(lb - m)))
      fa <- tryCatch(suppressWarnings(stats::glm.fit(cbind(X1, Fq), YY[, b], family = stats::binomial())), error = function(e) NULL)
      TLR[b] <- if (is.null(fa)) NA else DEV[b] - fa$deviance
    }
    ## MINP: each draw's p-values from the OTHER B draws, then the observed minimum ranked among the replicates'
    Tm <- cbind(TP, TFQ, TST); Tm[is.na(Tm)] <- Inf
    pm <- sapply(1:3, function(k) { v <- Tm[, k]; vapply(seq_along(v), function(b) (1 + sum(v[-b] >= v[b])) / B, 0) })
    pmin_ <- apply(pm, 1, min); p_minp <- (1 + sum(pmin_[-1] <= pmin_[1])) / (B + 1)
    pv <- c(bootp(TP), bootp(TPS), bootp(TFQ), dfs[1], bootp(TST), dfs[2], bootp(TFQS), dfs[3], bootp(THB), p_minp, bootp(TLR))
    chk <- NA
    if (j$bench == "liu") {
      chk <- as.integer(isTRUE(all.equal(c(pv[3], pv[7]), c(j$p1_fq[ii], j$p1_fql[ii]), tolerance = 1e-6)))
      if (chk != 1L) stop(sprintf("liu S%d n%d ci%d rep%d: FQ/FQS %.4f/%.4f do not reproduce P1 %.4f/%.4f", j$S, j$n, j$ci, i,
                                  pv[3], pv[7], j$p1_fq[ii], j$p1_fql[ii]))
    }
    ## published rivals on the observed fit
    dd <- as.data.frame(X); names(dd) <- paste0("v", seq_len(p)); dd$y <- y
    g0 <- suppressWarnings(stats::glm(y ~ ., data = dd, family = stats::binomial()))
    bt <- battery(g0); p_st <- tryCatch(stukel_pub(g0), error = function(e) NA_real_)
    p_lc <- tryCatch(unname(lc_fast(y, f0$fitted.values, X1, lapply(seq_len(p), function(q) X[, q]))["p"]), error = function(e) NA_real_)
    row <- c(j$bench, j$cell, j$family, j$n, j$kind, j$ci, j$C, i, dseed, sum(y), nf, sprintf("%.6g", pv),
             sprintf("%.6g", c(bt[["hl"]], p_st, p_lc, bt[["or"]], bt[["copas"]])), chk,
             sprintf("%.2f", c(proc.time()[["elapsed"]] - t0, t_proj)))
    stopifnot(length(row) == length(COLS))
    cat(paste(row, collapse = ","), "\n", sep = "", file = j$file, append = TRUE)
  }
  j$file
}

if (length(todo)) {
  t0 <- Sys.time(); cl <- parallel::makeCluster(min(NW, length(todo)))
  parallel::clusterExport(cl, c("COLS", "HERE", "PAP", "done_reps")); invisible(parallel::clusterCall(cl, worker_init))
  res <- parallel::parLapplyLB(cl, todo, function(j, rc) tryCatch(rc(j), error = function(e) paste("FAILED:", conditionMessage(e))), rc = run_chunk)
  parallel::stopCluster(cl); bad <- grep("^FAILED", unlist(res), value = TRUE)
  cat(sprintf("wall %.1f min | failed chunks %d | %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), length(bad), format(Sys.time())))
  if (length(bad)) cat(head(bad, 20), sep = "\n")
}
R <- do.call(rbind, lapply(Filter(file.exists, vapply(jobs, `[[`, "", "file")), utils::read.csv))
cat(sprintf("rows on disk: %d of %d\n", if (is.null(R)) 0L else nrow(R), sum(lengths(lapply(jobs, `[[`, "ids")))))
if (!is.null(R) && MODE == "time") print(R[, c("bench", "cell", "n", "p_proj", "p_projs", "p_fq", "p_st", "p_fqs", "p_hb", "p_minp", "p_lrq",
                                                "p_hl", "p_stukel", "p_lc", "p_or", "p_copas", "liu_check", "t_total", "t_proj")])
