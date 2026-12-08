# t1_liu_hosmer.R -- analytic local power on Liu S1-S4 and the Hosmer (1997) alternatives (34_LOCAL_POWER_MAP.md).
# For every design draw: build the X-only objects once, then evaluate every cell that shares that design.
#   Liu:    one draw of (S, n) serves the four C cells; ROOMB = Bayes test over Liu-type atoms
#           (+-C' x_j^2 for non-binary j, +-C' x_j x_k, C' in .25-1) on the draw's covariates.
#   Hosmer: group U (x ~ U(-3,3), fit y ~ x) serves the 14 cells Q, Ia, L; group B (x, d, fit y ~ x + d) the 4 Ib cells.
#           ROOMA = Bayes test over the group's own departures at that n; ROOMB = the same with both signs.
# Rows: results/theory/rows/<bench>_<group>_n<n>.csv (one row per draw x cell), grid powers in *_grid.csv.
# Seeds (Mersenne-Twister, reset before every set.seed): design 340,000,000 + 1e6 * group + 1e5 * n index + draw;
# Monte Carlo normals: design seed + 50,000.
#
# Usage: Rscript t1_liu_hosmer.R <liu|hosmer> <groups, e.g. 1,2,3,4 or U,B> <n list> <draws> [N mc, default 4000]
source(file.path("code", "theory", "t1_common.R"))
source(file.path(HERE, "code", "designs", "hosmer97_design.R"))
args <- commandArgs(TRUE)
BENCH <- args[1]; GROUPS <- strsplit(args[2], ",")[[1]]; NS <- as.integer(strsplit(args[3], ",")[[1]])
MDRAW <- as.integer(args[4]); NMC <- if (length(args) >= 5) as.integer(args[5]) else 4000L
ROWD <- file.path(TH, "map_rows"); dir.create(ROWD, showWarnings = FALSE, recursive = TRUE)
BANK <- readRDS(file.path(HERE, "results", "s3", "bank.rds"))
CS <- c(0.25, 0.5, 0.75, 1)

liu_X <- function(n, S) switch(S,
  cbind(x1 = runif(n, -3, 3)),
  cbind(x1 = runif(n, -3, 3), x2 = rnorm(n, 0, 1.5), x3 = rt(n, 4)),
  cbind(x1 = runif(n, -3, 3), x2 = rbinom(n, 1, 0.5)),
  cbind(x1 = runif(n, -3, 3), x2 = runif(n, -3, 3)))
liu_eta <- function(X, S, C) switch(S,
  -1.963 + 0.982 * X[, 1] + C * X[, 1]^2,
  -2 + 0.3 * X[, 1] + 0.3 * X[, 2] + 0.3 * X[, 3] + C * X[, 1]^2,
  -1.972 + 0.135 * X[, 1] + 1.117 * X[, 2] + C * X[, 1] * X[, 2],
  0.3 * X[, 1] + 0.3 * X[, 2] + C * X[, 1] * X[, 2])
liu_atoms <- function(X) {
  p <- ncol(X); nb <- nonbin(X)
  sh <- cbind(if (length(nb)) X[, nb, drop = FALSE]^2 else NULL,
              if (p >= 2) do.call(cbind, lapply(seq_len(ncol(utils::combn(p, 2))), function(q) { pr <- utils::combn(p, 2)[, q]; X[, pr[1]] * X[, pr[2]] })) else NULL)
  A <- do.call(cbind, lapply(CS, function(C) C * sh)); cbind(A, -A)
}
hos_cells <- function(group) if (group == "U") c(sprintf("Q_J%.2f", HOSMER97_J), sprintf("Ia_I%.1f", HOSMER97_I), names(HOSMER97_LINKS)) else sprintf("Ib_I%.1f", HOSMER97_I)
hos_X <- function(n, group) if (group == "U") cbind(x = runif(n, -3, 3)) else cbind(x = runif(n, -3, 3), d = rbinom(n, 1, 0.5))
hos_ptrue <- function(X, cell) {
  x <- X[, 1]
  if (startsWith(cell, "Q_J")) { b <- quad_coef(as.numeric(sub("Q_J", "", cell))); return(plogis(b[["b0"]] + b[["b1"]] * x + b[["b2"]] * x^2)) }
  if (startsWith(cell, "Ia_I")) { b <- inter_coef(as.numeric(sub("Ia_I", "", cell)))     # d unobserved: the marginal in x
    return(0.5 * plogis(b[["b0"]] + b[["b1"]] * x) + 0.5 * plogis(b[["b0"]] + b[["b2"]] + (b[["b1"]] + b[["b3"]]) * x)) }
  if (startsWith(cell, "Ib_I")) { b <- inter_coef(as.numeric(sub("Ib_I", "", cell)))
    return(plogis(b[["b0"]] + b[["b1"]] * x + b[["b2"]] * X[, 2] + b[["b3"]] * x * X[, 2])) }
  a <- HOSMER97_LINKS[[cell]]; plogis(stukel_h(0.8 * x, a[["a1"]], a[["a2"]]))
}

for (g in GROUPS) for (n in NS) {
  gi <- if (BENCH == "liu") as.integer(g) else match(g, c("U", "B")) + 10L
  nidx <- match(n, c(50L, 100L, 500L)); tag <- sprintf("%s_%s_n%03d", BENCH, g, n)
  fo <- file.path(ROWD, paste0(tag, ".csv")); fg <- file.path(ROWD, paste0(tag, "_grid.csv"))
  have <- done_keys(fo, c("draw", "cell")); cells <- if (BENCH == "liu") sprintf("C%.2f", CS) else hos_cells(g)
  for (dr in seq_len(MDRAW)) {
    if (all(paste(dr, cells, sep = "_") %in% have)) next
    t0 <- proc.time()[["elapsed"]]
    sd0 <- 340000000L + 1000000L * gi + 100000L * nidx + dr
    seed_at(sd0); X <- if (BENCH == "liu") liu_X(n, as.integer(g)) else hos_X(n, g)
    if (any(apply(X, 2, function(v) length(unique(v)) < 2))) next          # a constant column: no fit possible
    X1 <- cbind(1, X); xo <- x_objects(X, BANK)
    seed_at(sd0 + 50000L); Xi <- matrix(rnorm(NMC * (n - ncol(X1))), NMC)
    tb <- proc.time()[["elapsed"]] - t0
    if (BENCH == "liu") {
      room <- list(ROOMB = liu_atoms(X)); PT <- lapply(CS, function(C) plogis(liu_eta(X, as.integer(g), C)))
    } else {
      PT <- lapply(cells, function(cl) hos_ptrue(X, cl)); Gd <- sapply(PT, qlogis)
      room <- list(ROOMA = Gd, ROOMB = cbind(Gd, -Gd))
    }
    for (ci in seq_along(cells)) {
      if (paste(dr, cells[ci], sep = "_") %in% have) next
      tc <- proc.time()[["elapsed"]]
      r <- eval_cell(X, X1, PT[[ci]], xo, Xi, room = room)
      ids <- c(bench = BENCH, group = g, n = n, draw = dr, cell = cells[ci])
      append_row(fo, c(ids, fmt(r$out), t_build = sprintf("%.2f", tb), t_cell = sprintf("%.2f", proc.time()[["elapsed"]] - tc)))
      append_row(fg, c(ids, stats::setNames(sprintf("%.5g", r$grid), c(paste0("L", seq_len(nrow(WGRID))), paste0("F", seq_len(nrow(WGRID)))))))
    }
    cat(sprintf("%s draw %d done in %.1f s (build %.1f) | %s\n", tag, dr, proc.time()[["elapsed"]] - t0, tb, format(Sys.time()))); flush.console()
  }
}
utils::write.csv(WGRID, file.path(TH, "minimax_weight_grid.csv"), row.names = FALSE)
