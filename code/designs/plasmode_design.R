# plasmode_design.R -- the plasmode benchmark of 31_PLASMODE_BENCHMARK_SPEC.md.
#
#   build_plasmode_truth()   once: prepare the 18 source sets exactly as census0.R::prep() does, decide eligibility per n,
#                            choose the top-k(n) covariates by importance (a factor's dummies stay together), fit the
#                            main-effects model of the real outcome on that subset (FULL set) and store the shape inputs.
#                            Output: results/plasmode/truth.rds
#   make_plasmode(T, s, n, fam, rep)   one data set: rows, (departure), outcome, fitted design. Spec sec. 2-3, seeds sec. 5.
#
# Families: 0 NULL, 1 QUAD, 2 SAT, 3 THR, 4 VSH, 5 BM, 6 LINK. Every set.seed is preceded by RNGkind("L'Ecuyer-CMRG").
# Covariates in prep() are already standardised for continuous / ordinal columns; z and u below are recomputed on the
# full set exactly as the spec defines them (z = (x - mean)/sd, u = average rank / N).

PLASMODE_SETS <- c("lowbwt", "glow500", "burn1000", "nhanes", "PimaIndiansDiabetes2", "BreastCancer", "appendicitis",
                   "haberman", "heart_disease_cleveland", "heart_disease_hungarian", "heart_disease_va_long_beach",
                   "horse_colic_surgery", "saheart", "analcatdata_boxing1", "analcatdata_boxing2",
                   "credit_approval_germany", "phoneme", "profb")          # index s = position; magic (19) reserved, not used
PLASMODE_FAMS <- c("NULL", "QUAD", "SAT", "THR", "VSH", "BM", "LINK")
KN <- function(n, p) if (n == 50) 3L else if (n == 100) 6L else min(p, 20L)

build_plasmode_truth <- function(here, out_file) {
  CENSUS_LIB_ONLY <- TRUE                                   # census0.R: functions only, no run
  e <- new.env(); assign("CENSUS_LIB_ONLY", TRUE, envir = e)
  src <- readLines(file.path(here, "census0.R"))
  ## census0.R finds its own folder from --file; give it the folder explicitly instead
  src <- sub("^HERE <- dirname.*$", sprintf("HERE <- \"%s\"", here), src)
  eval(parse(text = src), envir = e)
  sets <- c(e$part_A(), e$part_B())
  names(sets) <- vapply(sets, `[[`, "", "name")
  T <- list()
  for (s in seq_along(PLASMODE_SETS)) {
    nm <- PLASMODE_SETS[s]; P <- e$prep(sets[[nm]])
    if (P$reason != "") stop("set ", nm, " fails prep(): ", P$reason)
    Xs <- P$Xs; y <- P$y; N <- nrow(Xs); minshare <- P$minority / N
    full <- suppressWarnings(glm(y ~ Xs, family = binomial()))
    b <- coef(full)[-1]; b[!is.finite(b)] <- 0
    imp <- e$importance(Xs, b, P$var)$var                    # variable importance, sorted
    Z <- scale(Xs); U <- apply(Xs, 2, function(v) rank(v) / N)
    for (n in c(50L, 100L, 500L)) {
      elig <- N >= 2 * n && n * minshare >= 10 && P$p >= 3
      if (!elig) next
      k <- KN(n, P$p); vars <- names(imp)[seq_len(min(k, length(imp)))]
      cols <- colnames(Xs)[P$var[colnames(Xs)] %in% vars]
      if (n == 500L) cols <- cols[seq_len(min(length(cols), 20L))]
      fit <- suppressWarnings(glm(y ~ Xs[, cols, drop = FALSE], family = binomial()))
      bt <- coef(fit); bt[!is.finite(bt)] <- 0
      eta_full <- drop(cbind(1, Xs[, cols, drop = FALSE]) %*% bt)
      T[[sprintf("%d_%d", s, n)]] <- list(s = s, set = nm, stratum = sets[[nm]]$stratum, N = N, n = n, cols = cols,
        type = P$type[cols], beta = bt, X = Xs[, cols, drop = FALSE], Z = Z[, cols, drop = FALSE], U = U[, cols, drop = FALSE],
        e = (eta_full - mean(eta_full)) / stats::sd(eta_full), importance_rank = match(P$var[cols], names(imp)))
    }
  }
  saveRDS(T, out_file)
  invisible(T)
}

## one data set. Returns list(X, y, info) or NULL when the family does not apply (BM without a binary covariate).
make_plasmode <- function(T, s, n, fam, rep) {
  tr <- T[[sprintf("%d_%d", s, n)]]; if (is.null(tr)) stop("set ", s, " is not eligible at n = ", n)
  nidx <- match(n, c(50L, 100L, 500L))
  dseed <- 60000000L + 10000000L * s + 1000000L * nidx + 100000L * fam + rep
  cont <- which(tr$type == "cont"); contord <- which(tr$type %in% c("cont", "ord")); bin <- which(tr$type == "bin")
  if (fam == 5L && (!length(bin) || !length(cont))) return(NULL)
  if (fam %in% c(1L, 2L, 4L) && !length(cont)) return(NULL)
  RNGkind("L'Ecuyer-CMRG"); set.seed(dseed)
  data_state <- NULL
  ## departure parameters (their own stream), drawn once; redrawn only if lambda is ~ 0 on the drawn rows
  dep_state <- NULL; dep <- NULL
  draw_dep <- function() {                                  # spec order: covariate(s), type, parameters, sign (t follows)
    dp <- switch(PLASMODE_FAMS[fam + 1],
      QUAD = list(j = cont[sample.int(length(cont), 1)]),
      SAT  = { j <- cont[sample.int(length(cont), 1)]; ty <- if (stats::runif(1) < .5) "A" else "B"; list(j = j, type = ty, kappa = stats::runif(1, .5, 1.5)) },
      THR  = list(j = contord[sample.int(length(contord), 1)], tau = stats::runif(1, .2, .8)),
      VSH  = list(j = cont[sample.int(length(cont), 1)], c = stats::runif(1, -1, 1)),
      BM   = { k <- bin[sample.int(length(bin), 1)]; list(k = k, j = cont[sample.int(length(cont), 1)]) },
      LINK = list(type = if (stats::runif(1) < .5) "sym" else "asym"))
    dp$sg <- sample(c(-1, 1), 1); dp
  }
  dvec <- function(dp, rows) {
    z <- function(j) tr$Z[rows, j]
    v <- switch(PLASMODE_FAMS[fam + 1],
      QUAD = z(dp$j)^2,
      SAT  = if (dp$type == "A") log(1 + (tr$Z[rows, dp$j] - min(tr$Z[, dp$j]))) else tanh(z(dp$j) / dp$kappa),
      THR  = as.numeric(tr$U[rows, dp$j] > dp$tau),
      VSH  = abs(z(dp$j) - dp$c),
      BM   = (tr$X[rows, dp$k] - mean(tr$X[, dp$k])) * z(dp$j),
      LINK = { e <- tr$e[rows]; if (dp$type == "sym") e * abs(e) else e^2 })
    dp$sg * v
  }
  redraws <- 0L; dep_redraws <- 0L
  if (fam > 0L) { RNGkind("L'Ecuyer-CMRG"); set.seed(dseed + 1000000000L); dep <- draw_dep(); t_target <- stats::runif(1, 2.5, 5)
                  dep_state <- .Random.seed }
  RNGkind("L'Ecuyer-CMRG"); set.seed(dseed); data_state <- .Random.seed
  for (attempt in 1:21) {
    assign(".Random.seed", data_state, envir = globalenv())
    rows <- sample.int(tr$N, n)
    X <- tr$X[rows, , drop = FALSE]; X1 <- cbind(1, X); eta0 <- drop(X1 %*% tr$beta); p0 <- stats::plogis(eta0)
    lam <- NA; add <- 0
    ## Degenerate row draw (a covariate constant on the drawn rows, so X1'WX1 is singular). The null family redraws such
    ## a draw through the fit check below; before 2 Dec the departure families stopped with a solve() error here instead.
    ## Now they redraw too, continuing the data stream. A draw that was not degenerate is unchanged (36 Amendment D).
    if (fam > 0L && is.null(tryCatch(solve(crossprod(X1 * (p0 * (1 - p0)), X1)), error = function(e) NULL))) {
      data_state <- .Random.seed; redraws <- redraws + 1L
      if (attempt == 21) stop(sprintf("degenerate row draw after 20 redraws (s %d n %d fam %d rep %d)", s, n, fam, rep))
      next
    }
    if (fam > 0L) {
      for (k in 1:21) {
        d <- dvec(dep, rows); w <- p0 * (1 - p0)
        Mi <- solve(crossprod(X1 * w, X1)); C <- crossprod(X1 * w, d)
        lam <- sum(d^2 * w) - drop(crossprod(C, Mi %*% C))
        if (lam >= 1e-8) break
        if (k == 21) stop(sprintf("departure lambda ~ 0 after 20 redraws (s %d n %d fam %d rep %d)", s, n, fam, rep))
        assign(".Random.seed", dep_state, envir = globalenv()); dep <- draw_dep(); t_target <- stats::runif(1, 2.5, 5)
        dep_state <- .Random.seed; dep_redraws <- dep_redraws + 1L
        assign(".Random.seed", data_state, envir = globalenv()); rows <- sample.int(tr$N, n)   # same rows again
      }
      add <- (t_target / sqrt(lam)) * d
    }
    y <- as.integer(stats::runif(n) <= stats::plogis(eta0 + add))
    data_state <- .Random.seed                                 # a redraw continues the same stream
    warn <- FALSE
    f <- withCallingHandlers(tryCatch(stats::glm.fit(X1, y, family = stats::binomial()), error = function(e) NULL),
                             warning = function(w) { warn <<- TRUE; invokeRestart("muffleWarning") })
    bad <- is.null(f) || !f$converged || warn || any(!is.finite(f$coefficients)) ||
           any(abs(f$coefficients[-1] * apply(X, 2, stats::sd)) > 15)
    if (!bad) break
    redraws <- redraws + 1L
    if (attempt == 21) stop(sprintf("fit failure after 20 redraws (s %d n %d fam %d rep %d)", s, n, fam, rep))
  }
  list(X = X, y = y, rows = rows, info = list(dseed = dseed, redraws = redraws, dep_redraws = dep_redraws, dep = dep,
       t = if (fam > 0L) t_target else NA, lambda = lam, set = tr$set, stratum = tr$stratum,
       dep_rank = if (fam > 0L && !is.null(dep$j)) tr$importance_rank[dep$j] else NA))
}
