# Census Stage 0 (plan: 25_CENSUS_STAGE0_PLAN.md). Analytic: no test is bootstrapped.
#   Rscript census0.R A        Part A (installed sources: aplore3, mlbench)
#   Rscript census0.R B        Part B (PMLB files in data/census/pmlb)
#   Rscript census0.R power    leave-one-set-out local-power comparison over every processed set
# One R process (at most 2 cores while P2 runs).

suppressPackageStartupMessages({ library(mgcv); library(splines); library(CompQuadForm) })
args <- commandArgs(trailingOnly = TRUE)
MODE <- if (length(args)) args[1] else "A"
ONLY <- if (length(args) > 1) args[2] else NA          # optional single set, for timing
fa <- commandArgs(trailingOnly = FALSE)
HERE <- dirname(normalizePath(sub("^--file=", "", fa[grep("^--file=", fa)])))
ROOT <- normalizePath(file.path(HERE, "..", ".."))   # this file sits in code/common
OUT <- file.path(ROOT, "results", "census0"); dir.create(file.path(OUT, "sets"), recursive = TRUE, showWarnings = FALSE)
CENSUS_DIR <- file.path(ROOT, "data", "census"); dir.create(CENSUS_DIR, showWarnings = FALSE)
REG <- file.path(CENSUS_DIR, "datasets.csv")
R_NULL <- 19L; K_FOLD <- 5L; K_PAIRS <- 10L; T_GRID <- c(2.5, 3, 3.5, 4, 4.5, 5); ALPHA <- 0.05

# ---------------------------------------------------------------------------
# Data sets
# ---------------------------------------------------------------------------
yes <- function(f, lev) as.integer(f == lev)
part_A <- function() {
  suppressWarnings(suppressPackageStartupMessages({ library(aplore3); library(mlbench) }))
  e <- new.env()
  L <- list()
  add <- function(name, source, licence, stratum, y, X, dropped) {
    L[[length(L) + 1]] <<- list(name = name, source = source, licence = licence, stratum = stratum,
                                 y = y, X = X, dropped = dropped)
  }
  a3 <- "aplore3 (GPL-3)"
  d <- aplore3::lowbwt;  add("lowbwt", "aplore3", a3, "clinical", yes(d$low, "< 2500 g"), d[, c("age","lwt","race","smoke","ptl","ht","ui","ftv")], "id, bwt")
  d <- aplore3::icu;     add("icu", "aplore3", a3, "clinical", yes(d$sta, "Died"), d[, setdiff(names(d), c("id","sta"))], "id")
  d <- aplore3::chdage;  add("chdage", "aplore3", a3, "clinical", yes(d$chd, "Yes"), d[, "age", drop = FALSE], "id, agegrp")
  d <- aplore3::glow500; add("glow500", "aplore3", a3, "clinical", yes(d$fracture, "Yes"),
                             d[, c("priorfrac","age","weight","height","premeno","momfrac","armassist","smoke","raterisk")],
                             "sub_id, site_id, phy_id, fracscore, bmi")
  d <- aplore3::myopia;  add("myopia", "aplore3", a3, "clinical", yes(d$myopic, "Yes"),
                             d[, setdiff(names(d), c("id","studyyear","myopic","diopterhr"))], "id, studyyear, diopterhr")
  d <- aplore3::burn1000; add("burn1000", "aplore3", a3, "clinical", yes(d$death, "Dead"),
                              d[, c("age","gender","race","tbsa","inh_inj","flame")], "id, facility")
  d <- aplore3::nhanes;  ok <- !is.na(d$obese)
  d <- d[ok, ];          add("nhanes", "aplore3", a3, "clinical", yes(d$obese, "Yes"),
                             d[, setdiff(names(d), c("id","samplewt","psu","strata","bmi","wt","ht","obese"))],
                             "id, samplewt, psu, strata, bmi, wt, ht")
  mb <- "mlbench (GPL-2)"
  data(PimaIndiansDiabetes2, package = "mlbench", envir = e); d <- e$PimaIndiansDiabetes2
  add("PimaIndiansDiabetes2", "mlbench", mb, "clinical", yes(d$diabetes, "pos"), d[, setdiff(names(d), "diabetes")], "")
  data(BreastCancer, package = "mlbench", envir = e); d <- e$BreastCancer
  X <- as.data.frame(lapply(d[, 2:10], function(v) as.numeric(as.character(v))))
  add("BreastCancer", "mlbench", mb, "clinical", yes(d$Class, "malignant"), X, "Id")
  data(HouseVotes84, package = "mlbench", envir = e); d <- e$HouseVotes84
  add("HouseVotes84", "mlbench", mb, "ML", yes(d$Class, "republican"), d[, -1], "")
  data(Ionosphere, package = "mlbench", envir = e); d <- e$Ionosphere
  add("Ionosphere", "mlbench", mb, "ML", yes(d$Class, "good"), d[, setdiff(names(d), c("V2","Class"))], "V2 (constant)")
  data(Sonar, package = "mlbench", envir = e); d <- e$Sonar
  add("Sonar", "mlbench", mb, "ML", yes(d$Class, "M"), d[, setdiff(names(d), "Class")], "")
  L
}

PMLB_CLIN <- c("appendicitis","biomed","breast_cancer","breast_cancer_wisconsin_diagnostic","dis","haberman",
               "heart_disease_cleveland","heart_disease_hungarian","heart_disease_va_long_beach",
               "heart_disease_zurich","hepatitis","horse_colic_surgery","hypothyroid","saheart","spect")
PMLB_ML <- c("analcatdata_boxing1","analcatdata_boxing2","analcatdata_creditscore","analcatdata_lawsuit",
             "credit_approval_australia","credit_approval_germany","irish","magic","phoneme","prnn_crabs",
             "profb","titanic")
part_B <- function() {
  L <- list()
  for (nm in c(PMLB_CLIN, PMLB_ML)) {
    f <- file.path(CENSUS_DIR, "pmlb", paste0(nm, ".tsv.gz"))
    if (!file.exists(f)) { message("missing ", f); next }
    d <- read.delim(gzfile(f))
    y <- d$target; X <- d[, setdiff(names(d), "target"), drop = FALSE]
    lev <- sort(unique(y)); yy <- as.integer(y == lev[2])
    if (mean(yy) > 0.5) yy <- 1L - yy                        # event = minority class
    # integer-coded nominal columns (3-9 distinct integer values) become factors
    for (v in names(X)) {
      u <- unique(X[[v]][!is.na(X[[v]])])
      if (length(u) >= 3 && length(u) <= 9 && all(u == round(u))) X[[v]] <- factor(X[[v]])
    }
    # plan rule 4: if the dummies would push p above 30, revert factors (most levels first) to numeric
    pcount <- function(X) sum(vapply(X, function(v) if (is.factor(v)) nlevels(droplevels(v)) - 1L else 1L, 1L))
    while (pcount(X) > 30 && any(vapply(X, is.factor, TRUE))) {
      fv <- names(X)[vapply(X, is.factor, TRUE)]
      big <- fv[which.max(vapply(X[fv], nlevels, 1L))]
      X[[big]] <- as.numeric(as.character(X[[big]]))
    }
    L[[length(L) + 1]] <- list(name = nm, source = "PMLB", licence = "PMLB (MIT; source licence varies)",
                               stratum = if (nm %in% PMLB_CLIN) "clinical" else "ML", y = yy, X = X, dropped = "")
  }
  L
}

# ---------------------------------------------------------------------------
# Preparation and inclusion rules (plan sec. 1.1)
# ---------------------------------------------------------------------------
prep <- function(s) {
  X <- s$X; y <- s$y
  miss <- vapply(X, function(v) mean(is.na(v)), 1)
  dropNA <- names(X)[miss > 0.20]
  X <- X[, miss <= 0.20, drop = FALSE]
  cc <- complete.cases(X) & !is.na(y); X <- X[cc, , drop = FALSE]; y <- y[cc]
  cols <- list(); type <- character(); var <- character()
  for (v in names(X)) {
    u <- X[[v]]
    if (is.factor(u) || is.character(u)) {
      u <- droplevels(factor(u)); nl <- nlevels(u)
      if (nl < 2) next
      if (nl == 2) { cols[[v]] <- as.numeric(u == levels(u)[2]); type[v] <- "bin"; var[v] <- v }
      else for (l in levels(u)[-1]) { nm <- paste0(v, "_", make.names(l)); cols[[nm]] <- as.numeric(u == l); type[nm] <- "bin"; var[nm] <- v }
    } else {
      nu <- length(unique(u))
      if (nu < 2) next
      if (nu == 2) { cols[[v]] <- as.numeric(u == max(u)); type[v] <- "bin" }
      else { cols[[v]] <- (u - mean(u)) / sd(u); type[v] <- if (nu >= 5) "cont" else "ord" }
      var[v] <- v
    }
  }
  Xs <- do.call(cbind, cols); colnames(Xs) <- names(cols)
  keep <- apply(Xs, 2, function(c) length(unique(c)) > 1)
  Xs <- Xs[, keep, drop = FALSE]; type <- type[colnames(Xs)]; var <- var[colnames(Xs)]
  colnames(Xs) <- make.names(colnames(Xs), unique = TRUE); names(type) <- names(var) <- colnames(Xs)
  n <- nrow(Xs); p <- ncol(Xs); minority <- min(sum(y), n - sum(y))
  reason <- ""
  if (n < 100) reason <- "n < 100"
  else if (minority < 20) reason <- "minority < 20"
  else if (p > 30) reason <- "p > 30"
  fit <- NULL
  if (reason == "") {
    warn <- FALSE
    fit <- withCallingHandlers(glm(y ~ Xs, family = binomial()),
                               warning = function(w) { warn <<- TRUE; invokeRestart("muffleWarning") })
    b <- coef(fit)
    if (!fit$converged || warn || any(!is.finite(b)) || any(abs(b[-1]) > 15)) reason <- "separation / no convergence"
  }
  list(Xs = Xs, y = y, type = type, var = var, n = n, p = p, minority = minority, reason = reason,
       dropNA = paste(dropNA, collapse = " "))
}

# ---------------------------------------------------------------------------
# Linear algebra in the sqrt(W) metric
# ---------------------------------------------------------------------------
orth <- function(M, tol = 1e-7) {           # orthonormal basis of span(M) (columns)
  if (is.null(M) || ncol(M) == 0) return(matrix(0, nrow(M), 0))
  nr <- sqrt(colSums(M^2)); M <- M[, nr > 1e-10 * max(1, max(nr)), drop = FALSE]
  if (ncol(M) == 0) return(M)
  M <- sweep(M, 2, sqrt(colSums(M^2)), "/")
  q <- qr(M, tol = tol); Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]; Q
}
proj_out <- function(M, Q) if (ncol(Q) == 0) M else M - Q %*% crossprod(Q, M)

main_fit <- function(Xs, y) {
  fit <- suppressWarnings(glm(y ~ Xs, family = binomial()))
  eta <- drop(fit$linear.predictors); p <- fit$fitted.values; w <- p * (1 - p)
  b <- coef(fit)[-1]; b[!is.finite(b)] <- 0
  list(eta = eta, p = p, w = w, sw = sqrt(w), b = b, X1 = cbind(1, Xs))
}

# importance: |beta_j| sd(x_j); variable importance = max over its columns
importance <- function(Xs, b, var) {
  ic <- abs(b) * apply(Xs, 2, sd); names(ic) <- colnames(Xs)
  iv <- tapply(ic, var, max)
  list(col = ic, var = sort(iv, decreasing = TRUE))
}

pair_list <- function(Xs, type, var) {
  cn <- colnames(Xs); out <- list()
  for (a in seq_along(cn)) for (b in seq_along(cn)) if (a < b && var[cn[a]] != var[cn[b]]) out[[length(out) + 1]] <- c(cn[a], cn[b])
  out
}

# Blocks used by the decomposition, FQ/FQI and the library ---------------------------------
build_blocks <- function(Xs, type, var, eta, b) {
  imp <- importance(Xs, b, var)
  et <- (eta - mean(eta)) / sd(eta)
  link <- cbind(L1 = et^2, L2 = et^3, L3 = et * abs(et))
  qc <- colnames(Xs)[type %in% c("cont", "ord")]
  quad <- if (length(qc)) { m <- Xs[, qc, drop = FALSE]^2; colnames(m) <- paste0("sq_", qc); m } else NULL
  cc <- colnames(Xs)[type == "cont"]
  nonq <- NULL; nonq_keyvar <- character(); nonq_b <- integer()
  # Bug fix (BreastCancer): ns(df = 4) fails when quantile knots coincide (heavy ties). Then use the
  # distinct interior quartiles as knots, or a cube if none remain.
  safe_ns <- function(x) tryCatch(ns(x, df = 4), error = function(e) {
    kn <- unique(quantile(x, c(.25, .5, .75))); kn <- kn[kn > min(x) & kn < max(x)]
    if (length(kn)) ns(x, knots = kn) else cbind(x^3) })
  for (j in cc) { m <- safe_ns(Xs[, j]); k <- ncol(m); colnames(m) <- paste0("ns_", j, "_", seq_len(k))
    nonq <- cbind(nonq, m); nonq_keyvar <- c(nonq_keyvar, rep(j, k)); nonq_b <- c(nonq_b, seq_len(k)) }
  prs <- pair_list(Xs, type, var)
  top2 <- names(imp$var)[1:min(2, length(imp$var))]
  P <- NULL; ptype <- character(); pvars <- list()
  for (pr in prs) {
    t1 <- type[pr[1]] == "bin"; t2 <- type[pr[2]] == "bin"
    tp <- if (t1 && t2) "BB" else if (t1 || t2) "BM" else "CC"
    if (all(c(var[pr[1]], var[pr[2]]) %in% top2) && length(top2) == 2) tp <- paste0("SS_", tp)
    P <- cbind(P, Xs[, pr[1]] * Xs[, pr[2]]); ptype <- c(ptype, tp); pvars[[length(pvars) + 1]] <- c(var[pr[1]], var[pr[2]])
  }
  if (!is.null(P)) colnames(P) <- vapply(prs, paste, "", collapse = "*")
  stuk <- cbind(0.5 * eta^2 * (eta >= 0), -0.5 * eta^2 * (eta < 0))
  list(link = link, quad = quad, nonq = nonq, nonq_keyvar = nonq_keyvar, nonq_b = nonq_b, P = P, ptype = ptype, pvars = pvars,
       stuk = stuk, imp = imp, qc = qc, cc = cc)
}

decompose <- function(g, mf, B) {
  n <- length(g); sw <- mf$sw
  Q1 <- orth(mf$X1 * sw)
  r <- proj_out(matrix(g * sw), Q1)
  tot <- sum(r^2) / n
  Qacc <- Q1; parts <- c()
  isSS <- grepl("^SS_", B$ptype); base <- sub("^SS_", "", B$ptype)
  blocks <- list(LINK = B$link, QUAD = B$quad, NONQUAD = B$nonq,
                 PAIR_SS = if (any(isSS)) B$P[, isSS, drop = FALSE] else NULL,
                 PAIR_BM = if (any(!isSS & base == "BM")) B$P[, !isSS & base == "BM", drop = FALSE] else NULL,
                 PAIR_CC = if (any(!isSS & base == "CC")) B$P[, !isSS & base == "CC", drop = FALSE] else NULL,
                 PAIR_BB = if (any(!isSS & base == "BB")) B$P[, !isSS & base == "BB", drop = FALSE] else NULL)
  for (f in names(blocks)) {
    M <- blocks[[f]]
    if (is.null(M) || ncol(M) == 0) { parts[f] <- 0; next }
    Qb <- orth(proj_out(M * sw, Qacc))
    if (ncol(Qb) == 0) { parts[f] <- 0; next }
    pr <- Qb %*% crossprod(Qb, r); parts[f] <- sum(pr^2) / n; r <- r - pr; Qacc <- cbind(Qacc, Qb)
  }
  parts["REST"] <- sum(r^2) / n
  list(total = tot, parts = parts, u = drop(proj_out(matrix(g * sw), Q1)), Q1 = Q1)
}

# ---------------------------------------------------------------------------
# Cross-fitted GAM misfit (plan sec. 2)
# ---------------------------------------------------------------------------
score_pairs <- function(Xs, y, type, var, mf) {
  prs <- pair_list(Xs, type, var); if (!length(prs)) return(list())
  Q1 <- orth(mf$X1 * mf$sw); r <- (y - mf$p)
  st <- vapply(prs, function(pr) {
    z <- Xs[, pr[1]] * Xs[, pr[2]]; zt <- proj_out(matrix(z * mf$sw), Q1); v <- sum(zt^2)
    if (v < 1e-10) return(0); (sum(z * r))^2 / v }, 1)
  prs[order(-st)][seq_len(min(K_PAIRS, length(prs)))]
}

crossfit_g <- function(Xs, y, type, var, seed) {
  n <- nrow(Xs); RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
  fold <- integer(n)
  for (cl in 0:1) { idx <- which(y == cl); fold[idx] <- sample(rep_len(1:K_FOLD, length(idx))) }
  g <- numeric(n); nfail <- 0L
  df <- as.data.frame(Xs); names(df) <- colnames(Xs)
  for (k in 1:K_FOLD) {
    tr <- fold != k; te <- fold == k
    mf <- main_fit(Xs[tr, , drop = FALSE], y[tr])
    bfull <- coef(suppressWarnings(glm(y[tr] ~ Xs[tr, , drop = FALSE], family = binomial())))
    bfull[!is.finite(bfull)] <- 0
    e0 <- drop(cbind(1, Xs) %*% bfull)
    prs <- score_pairs(Xs[tr, , drop = FALSE], y[tr], type, var, mf)
    d <- df; d$y <- y; d$e0 <- e0
    cc <- colnames(Xs)[type == "cont" & apply(Xs[tr, , drop = FALSE], 2, function(v) length(unique(v)) >= 5)]
    oc <- setdiff(colnames(Xs)[type %in% c("cont", "ord")], cc)
    # Amendment 1: every parametric extra term (ordinal squares, products) enters as a one-coefficient
    # ridge-penalized term, s(v, bs = "re"), so REML can shrink it (unpenalized products blew up at small n).
    for (j in oc) d[[paste0("sq_", j)]] <- d[[j]]^2
    terms <- c("offset(e0)", "s(e0, k = 5, bs = 'cr')",
               if (length(cc)) sprintf("s(%s, k = 5, bs = 'cr')", cc),
               if (length(oc)) sprintf("s(sq_%s, bs = 're')", oc))
    pnames <- character(length(prs))
    for (i in seq_along(prs)) { pn <- paste0("pp_", i); d[[pn]] <- d[[prs[[i]][1]]] * d[[prs[[i]][2]]]; pnames[i] <- pn }
    pt <- vapply(seq_along(prs), function(i) { pr <- prs[[i]]
      if (all(pr %in% cc) && all(apply(Xs[tr, pr, drop = FALSE], 2, function(v) length(unique(v)) >= 4)))
        sprintf("ti(%s, %s, k = c(4, 4), bs = 'cr')", pr[1], pr[2]) else sprintf("s(%s, bs = 're')", pnames[i]) }, "")
    pt_plain <- sprintf("s(%s, bs = 're')", pnames)
    try_fit <- function(tt) tryCatch(suppressWarnings(gam(as.formula(paste("y ~", paste(tt, collapse = " + "))),
                                     data = d[tr, ], family = binomial(), method = "REML", select = TRUE)),
                                     error = function(e) NULL)
    fit <- try_fit(c(terms, pt))
    if (is.null(fit)) fit <- try_fit(c(terms, pt_plain))
    if (is.null(fit)) { nfail <- nfail + 1L; next }
    g[te] <- drop(predict(fit, newdata = d[te, ], type = "link")) - e0[te]
  }
  # Amendment 2: held-out misfit winsorized at +-3 logits (extrapolation of a fold fit at small n),
  # applied identically to the observed data and to every null replicate.
  gmax <- max(abs(g))
  g <- pmax(pmin(g, 3), -3)
  list(g = g, nfail = nfail, gmax_raw = gmax)
}

run_set <- function(s, idx) {
  pr <- prep(s)
  row <- data.frame(set = s$name, source = s$source, licence = s$licence, stratum = s$stratum,
                    n_raw = length(s$y), p_raw = ncol(s$X), n = pr$n, p = pr$p,
                    n_cont = sum(pr$type == "cont"), n_ord = sum(pr$type == "ord"), n_bin = sum(pr$type == "bin"),
                    minority = pr$minority, dropped = s$dropped, dropped_missing = pr$dropNA,
                    included = pr$reason == "", reason = pr$reason, stringsAsFactors = FALSE)
  if (pr$reason != "") return(list(row = row))
  t0 <- Sys.time()
  one <- function(y, seed) {
    mf <- main_fit(pr$Xs, y)
    B <- build_blocks(pr$Xs, pr$type, pr$var, mf$eta, mf$b)
    cf <- crossfit_g(pr$Xs, y, pr$type, pr$var, seed)
    dc <- decompose(cf$g, mf, B)
    list(mf = mf, B = B, dc = dc, nfail = cf$nfail, gmax = cf$gmax_raw)
  }
  base_seed <- 31000000L + 1000L * idx
  obs <- one(pr$y, base_seed)
  t_obs <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  R <- if (t_obs * (R_NULL + 1) > 45) 9L else R_NULL
  nulls <- lapply(seq_len(R), function(r) {
    RNGkind("L'Ecuyer-CMRG"); set.seed(base_seed + r)
    ys <- rbinom(pr$n, 1, obs$mf$p)
    one(ys, base_seed + r)$dc
  })
  ntot <- vapply(nulls, function(z) z$total, 1)
  npart <- sapply(nulls, function(z) z$parts)
  nu0 <- rowMeans(npart); net <- pmax(obs$dc$parts - nu0, 0)
  share <- if (sum(net) > 0) net / sum(net) else net * NA
  detect <- obs$dc$total > max(ntot)
  parts <- data.frame(set = s$name, stratum = s$stratum, family = names(obs$dc$parts),
                      nu_obs = obs$dc$parts, nu_null_mean = nu0, nu_net = net, share = share, row.names = NULL)
  # quantities for the power step
  mf <- obs$mf; B <- obs$B; sw <- mf$sw; Q1 <- obs$dc$Q1
  u <- obs$dc$u; u <- u / sqrt(sum(u^2))
  rao <- function(Z) { if (is.null(Z) || ncol(Z) == 0) return(c(rho = 0, q = 0))
    Qz <- orth(proj_out(Z * sw, Q1)); c(rho = sum(crossprod(Qz, u)^2), q = ncol(Qz)) }
  FQ <- cbind(B$quad, B$P); FQI <- cbind(FQ, B$stuk)
  rq <- rao(FQ); rqi <- rao(FQI)
  # library with canonical keys
  roleQ <- setNames(seq_along(B$qc), B$qc[order(-B$imp$col[B$qc])])
  rk <- function(r) if (r <= 5) as.character(r) else "6+"
  vr <- setNames(seq_along(B$imp$var), names(B$imp$var))
  lib <- B$link; keys <- colnames(B$link)
  if (!is.null(B$quad)) { lib <- cbind(lib, B$quad); keys <- c(keys, paste0("Q_", vapply(B$qc, function(j) rk(roleQ[[j]]), ""))) }
  if (!is.null(B$nonq)) { lib <- cbind(lib, B$nonq)
    keys <- c(keys, paste0("N_", vapply(B$nonq_keyvar, function(j) rk(roleQ[[j]]), ""), "_", B$nonq_b)) }
  if (!is.null(B$P)) { lib <- cbind(lib, B$P)
    keys <- c(keys, vapply(seq_along(B$pvars), function(i) {
      r <- sort(c(vr[[B$pvars[[i]][1]]], vr[[B$pvars[[i]][2]]]))
      paste0("P_", sub("^SS_", "", B$ptype[i]), "_", rk(r[1]), "_", rk(r[2])) }, "")) }
  Ft <- proj_out(lib * sw, Q1); nr <- sqrt(colSums(Ft^2)); ok <- nr > 1e-8 * max(nr)
  Ft <- sweep(Ft[, ok, drop = FALSE], 2, nr[ok], "/"); keys <- keys[ok]
  mu <- drop(crossprod(Ft, u)); Sig <- crossprod(Ft)
  a <- solve(Sig + 0.1 * diag(ncol(Sig)), mu); en <- a^2 / sum(a^2)
  key_energy <- tapply(en, keys, sum)
  saveRDS(list(set = s$name, stratum = s$stratum, source = s$source, detect = detect, mu = mu, Sig = Sig,
               keys = keys, key_energy = key_energy, rho_FQ = rq[["rho"]], q_FQ = rq[["q"]],
               rho_FQI = rqi[["rho"]], q_FQI = rqi[["q"]], rho_lib = drop(mu %*% MASS::ginv(Sig) %*% mu)),
          file.path(OUT, "sets", paste0(s$name, ".rds")))
  row$detectable <- detect; row$nu_total <- obs$dc$total; row$nu_null_max <- max(ntot); row$R_null <- R
  row$gam_fail_obs <- obs$nfail; row$max_abs_g_obs <- obs$gmax; row$minutes <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2)
  list(row = row, parts = parts)
}

# ---------------------------------------------------------------------------
# Local power (plan sec. 5-8)
# ---------------------------------------------------------------------------
rao_power <- function(rho, q) if (q == 0) ALPHA else mean(1 - pchisq(qchisq(1 - ALPHA, q), q, ncp = rho * T_GRID^2))
qf_power <- function(mu, Sig, wcol) {
  e <- eigen(Sig, symmetric = TRUE); keep <- e$values > 1e-10 * max(e$values)
  U <- e$vectors[, keep, drop = FALSE]; D <- e$values[keep]
  M <- (sqrt(D) * t(U)) %*% (wcol * U) %*% diag(sqrt(D), length(D))
  M <- (M + t(M)) / 2
  em <- eigen(M, symmetric = TRUE); lam <- em$values; kk <- lam > 1e-10 * max(lam)
  lam <- lam[kk]; Qm <- em$vectors[, kk, drop = FALSE]
  m1 <- drop(crossprod(Qm, (t(U) %*% mu) / sqrt(D)))
  tail_p <- function(q, delta) { r <- davies(q, lam, delta = delta, acc = 1e-6, lim = 50000)
    if (r$ifault != 0) r <- list(Qq = imhof(q, lam, delta = delta)$Qq); r$Qq }
  crit <- uniroot(function(q) tail_p(q, rep(0, length(lam))) - ALPHA, c(0, sum(lam) * 50 + 50), tol = 1e-8)$root
  mean(vapply(T_GRID, function(t) tail_p(crit, (t * m1)^2), 1))
}

power_step <- function() {
  fs <- list.files(file.path(OUT, "sets"), full.names = TRUE)
  S <- lapply(fs, readRDS); names(S) <- vapply(S, `[[`, "", "set")
  det <- names(S)[vapply(S, `[[`, TRUE, "detect")]
  prior_from <- function(train) {
    if (!length(train)) return(NULL)
    allk <- unique(unlist(lapply(train, function(k) names(S[[k]]$key_energy))))
    m <- vapply(allk, function(k) mean(vapply(train, function(tn) { e <- S[[tn]]$key_energy; if (k %in% names(e)) e[[k]] else 0 }, 1)), 1)
    m
  }
  cp_power <- function(s, prior) {
    keys <- s$keys
    if (is.null(prior)) w <- rep(1, length(keys)) else {
      floor <- 0.01 * mean(prior[prior > 0])
      wk <- vapply(keys, function(k) if (k %in% names(prior) && prior[[k]] > 0) prior[[k]] else floor, 1)
      cnt <- table(keys)[keys]; w <- wk / as.numeric(cnt)
    }
    qf_power(s$mu, s$Sig, w)
  }
  rows <- lapply(det, function(nm) {
    s <- S[[nm]]
    tr <- setdiff(det, nm)
    tr_src <- tr[vapply(tr, function(k) S[[k]]$source != s$source, TRUE)]
    tr_str <- tr[vapply(tr, function(k) S[[k]]$stratum != s$stratum, TRUE)]
    data.frame(set = nm, stratum = s$stratum, source = s$source,
               power_FQ = rao_power(s$rho_FQ, s$q_FQ), power_FQI = rao_power(s$rho_FQI, s$q_FQI),
               power_CP = cp_power(s, prior_from(tr)),
               power_CP_LOSO = if (length(tr_src)) cp_power(s, prior_from(tr_src)) else NA,
               power_CP_LOStratum = if (length(tr_str)) cp_power(s, prior_from(tr_str)) else NA,
               power_CP_flat = cp_power(s, NULL),
               rho_FQ = s$rho_FQ, q_FQ = s$q_FQ, rho_FQI = s$rho_FQI, q_FQI = s$q_FQI, rho_lib = s$rho_lib,
               n_train = length(tr), stringsAsFactors = FALSE)
  })
  P <- do.call(rbind, rows); P$delta <- P$power_CP - P$power_FQI
  write.csv(P, file.path(OUT, "power.csv"), row.names = FALSE)
  summ <- function(sub, lab) {
    k <- nrow(sub); se <- function(x) if (k > 1) sd(x) / sqrt(k) else NA
    data.frame(group = lab, n_sets = k, FQ = mean(sub$power_FQ), FQI = mean(sub$power_FQI), CP = mean(sub$power_CP),
               CP_flat = mean(sub$power_CP_flat), delta = mean(sub$delta), se_delta = se(sub$delta),
               FQ_minus_FQI = mean(sub$power_FQ - sub$power_FQI), se_FQ_FQI = se(sub$power_FQ - sub$power_FQI))
  }
  SM <- rbind(summ(P, "overall"), summ(P[P$stratum == "clinical", ], "clinical"), summ(P[P$stratum == "ML", ], "ML"))
  write.csv(SM, file.path(OUT, "power_summary.csv"), row.names = FALSE)
  pass <- function(g) { r <- SM[SM$group == g, ]; r$n_sets >= 3 && is.finite(r$delta) && r$delta >= 0.02 }
  verdict <- if (pass("overall") && pass("clinical")) "GO to Stage 1" else "NO-GO"
  writeLines(c(paste("verdict:", verdict), capture.output(print(SM, digits = 3))), file.path(OUT, "verdict.txt"))
  print(SM, digits = 3); cat("verdict:", verdict, "\n")
}

# ---------------------------------------------------------------------------
upsert <- function(path, df) {
  if (file.exists(path)) {
    a <- read.csv(path, stringsAsFactors = FALSE)
    a <- a[!a$set %in% df$set, , drop = FALSE]
    for (c in setdiff(names(df), names(a))) a[[c]] <- rep(NA, nrow(a))
    for (c in setdiff(names(a), names(df))) df[[c]] <- NA
    df <- rbind(a, df[names(a)])
  }
  write.csv(df, path, row.names = FALSE)
}
if (!exists("CENSUS_LIB_ONLY")) {          # sourcing with CENSUS_LIB_ONLY defined loads the functions only
if (MODE == "power") { power_step(); quit(save = "no") }
sets <- if (MODE == "A") part_A() else part_B()
offset_idx <- if (MODE == "A") 0L else 100L
SKIP <- if (!is.na(ONLY) && startsWith(ONLY, "-")) substring(ONLY, 2) else NA   # "-name": all sets except name
if (!is.na(SKIP)) ONLY <- NA
for (i in seq_along(sets)) {
  s <- sets[[i]]
  if (!is.na(ONLY) && s$name != ONLY) next
  if (!is.na(SKIP) && s$name == SKIP) next
  cat(format(Sys.time()), "set", s$name, "\n"); flush.console()
  res <- tryCatch(run_set(s, offset_idx + i), error = function(e) { cat("ERROR", conditionMessage(e), "\n"); NULL })
  if (is.null(res)) next
  cat("   ", res$row$reason, if (isTRUE(res$row$included)) sprintf("detect=%s nu=%.4f nullmax=%.4f min=%.1f", res$row$detectable, res$row$nu_total, res$row$nu_null_max, res$row$minutes), "\n")
  # write as we go, set by set, replacing only this set's rows (two processes may share the files)
  upsert(file.path(OUT, paste0("sets_part", MODE, ".csv")), res$row)
  if (!is.null(res$parts)) upsert(file.path(OUT, paste0("parts_part", MODE, ".csv")), res$parts)
  upsert(REG, res$row[, c("set","source","licence","stratum","n_raw","p_raw","n","p","n_cont","n_ord","n_bin",
                          "minority","dropped","dropped_missing","included","reason")])
}
}
