# t1_analyze.R -- tables of 34_LOCAL_POWER_MAP.md from the analytic map (results/theory/map_rows) and the stored
# simulations (P2, P3, P0/S3 rows; results/theory/oracle_rows). Writes results/theory/*.csv and ANALYSIS.txt.
HERE <- normalizePath(".")   # run every script from the archive root
TH <- file.path(HERE, "results", "theory"); MR <- file.path(TH, "map_rows")
rbind_fill <- function(L) { L <- Filter(Negate(is.null), L); cols <- unique(unlist(lapply(L, names)))
  do.call(rbind, lapply(L, function(d) { d <- as.data.frame(d); for (c in setdiff(cols, names(d))) d[[c]] <- rep(NA, nrow(d)); d[cols] })) }
rd <- function(dir, pat) { f <- list.files(dir, pat, full.names = TRUE); if (!length(f)) return(NULL)
  rbind_fill(lapply(f, function(x) utils::read.csv(x, stringsAsFactors = FALSE))) }
sink(file.path(TH, "ANALYSIS.txt"), split = TRUE)
cat("t1_analyze.R,", format(Sys.time()), "\n\n")
WGRID <- as.matrix(utils::read.csv(file.path(TH, "minimax_weight_grid.csv")))

## ---------------- analytic map ----------------
liu <- rd(MR, "^liu_[1-4]_n[0-9]+\\.csv$"); hos <- rd(MR, "^hosmer_[UB]_n[0-9]+\\.csv$"); d2 <- rd(MR, "^d2_n[0-9]+\\.csv$")
liu$cellkey <- sprintf("S%s_%s", liu$group, liu$cell); hos$cellkey <- hos$cell
HAVE_D2 <- !is.null(d2); if (HAVE_D2) { d2$cellkey <- d2$cell; d2$family <- d2$cell }
TESTS <- c("ORACLE", "ORACLE1S", "FQ", "ST", "FQS", "AS", "PROJ", "PROJS", "LC", "HB", "MKH", "MKEQ", "GPBANK", "P",
           paste0("F", 1:5), "ROOMA", "ROOMB", "LB", "BAYESD2")
num <- function(d) { for (c in setdiff(names(d), c("bench", "group", "cell", "cellkey", "family"))) d[[c]] <- suppressWarnings(as.numeric(d[[c]])); d }
liu <- num(liu); hos <- num(hos); if (HAVE_D2) d2 <- num(d2)
liu$ROOMA <- liu$ORACLE1S; liu$FA_ROOMA <- NA                 # Liu: the cells of one setting differ only in size -> one-sided oracle
hos$family <- sub("_.*", "", hos$cell); hos$family[startsWith(hos$cell, "L_")] <- "L"
liu$family <- paste0("S", liu$group)
cellmean <- function(d, keys) {
  cols <- intersect(names(d), c(TESTS, paste0("FA_", TESTS), grep("^(df_|dfe_|kap_|top1_|top3_|ncp_)", names(d), value = TRUE)))
  a <- stats::aggregate(d[cols], d[keys], function(v) mean(v, na.rm = TRUE))
  a$draws <- stats::aggregate(d[cols[1]], d[keys], length)[[cols[1]]]; a
}
MAPL <- cellmean(liu, c("bench", "family", "cellkey", "n")); MAPH <- cellmean(hos, c("bench", "family", "cellkey", "n"))
MAPD <- if (HAVE_D2) cellmean(d2, c("bench", "family", "cellkey", "n")) else NULL
MAP <- rbind_fill(list(MAPL, MAPH, MAPD))
utils::write.csv(MAP, file.path(TH, "MAP_CELLS.csv"), row.names = FALSE)
cat(sprintf("analytic rows: Liu %d (draw x cell), Hosmer %d, D2 %d data sets\n", nrow(liu), nrow(hos), if (HAVE_D2) nrow(d2) else 0L))

## ---------------- simulated powers ----------------
P2R <- rd(file.path(HERE, "results", "p2", "rows"), "\\.csv$")
P3R <- rd(file.path(HERE, "results", "p3", "rows"), "\\.csv$")
rej <- function(p) as.numeric(p <= 0.05)
CS <- c(0, .25, .5, .75, 1)
simLH <- P2R[P2R$kind != 0, ]
simLH$cellkey <- ifelse(simLH$bench == "liu", sprintf("S%s_C%.2f", sub("S", "", simLH$cell), CS[simLH$ci + (simLH$ci == 0)]), simLH$cell)
simLH$key <- paste(simLH$bench, simLH$cellkey, simLH$n, simLH$rep)
SIMMAP <- c(FQ = "p_fq", ST = "p_st", FQS = "p_fqs", HB = "p_hb", PROJ = "p_proj", PROJS = "p_projs", LC = "p_lc")
for (t in names(SIMMAP)) simLH[[paste0("I_", t)]] <- rej(simLH[[SIMMAP[[t]]]])
if (!is.null(P3R)) {
  p3 <- P3R[P3R$bench %in% c("liu", "hosmer") & P3R$kind != 0, ]
  p3$cellkey <- ifelse(p3$bench == "liu", sprintf("S%s_C%.2f", sub("S", "", p3$cell), CS[p3$ci + (p3$ci == 0)]), p3$cell)
  p3$key <- paste(p3$bench, p3$cellkey, p3$n, p3$rep)
  m <- match(simLH$key, p3$key)
  P3MAP <- c(MKH = "p_mkh", MKEQ = "p_mkeq", GPBANK = "p_gpbank", P = "p_palone", F1 = "p_F1", F2 = "p_F2", F3 = "p_F3", F4 = "p_F4", F5 = "p_F5")
  for (t in names(P3MAP)) simLH[[paste0("I_", t)]] <- rej(p3[[P3MAP[[t]]]][m])
}
OR <- rd(file.path(TH, "oracle_rows"), "\\.csv$")
if (!is.null(OR)) {
  OR$cellkey <- ifelse(OR$bench == "liu", sprintf("S%s_C%.2f", sub("S", "", OR$cell), CS[OR$ci + (OR$ci == 0)]), OR$cell)
  m <- match(simLH$key, paste(OR$bench, OR$cellkey, OR$n, OR$rep))
  simLH$I_ORACLE <- rej(OR$p_oracle[m]); simLH$I_ORACLE1S <- rej(OR$p_oracle1s[m])
}
Icols <- grep("^I_", names(simLH), value = TRUE)
SIM <- stats::aggregate(simLH[Icols], simLH[c("bench", "cellkey", "n")], function(v) mean(v, na.rm = TRUE))
SIMN <- stats::aggregate(simLH[Icols], simLH[c("bench", "cellkey", "n")], function(v) sum(!is.na(v)))

## D2: per data set, paired with the analytic row of the same data set
if (HAVE_D2) {
  S3R <- rd(file.path(HERE, "results", "s3", "rows"), "\\.csv$"); PJ <- rd(file.path(HERE, "results", "s3", "rows_proj"), "\\.csv$")
  k3 <- paste(S3R$design, S3R$kind, S3R$rep); kd <- paste(d2$group, 1, d2$rep)
  d2$I_ORACLE <- rej(S3R$p_oracle[match(kd, k3)]); d2$I_LB <- rej(S3R$p_lb[match(kd, k3)]); d2$I_FQ <- rej(S3R$p_score[match(kd, k3)])
  d2$I_PROJ <- rej(PJ$p_proj[match(kd, paste(PJ$design, PJ$kind, PJ$rep))])
  if (!is.null(P3R)) { p3d <- P3R[P3R$bench == "d2" & P3R$kind == 1, ]; m <- match(paste(d2$group, d2$rep), paste(p3d$cell, p3d$rep))
    P3D <- c(MKH = "p_mkh", MKEQ = "p_mkeq", GPBANK = "p_gpbank", P = "p_palone", ST = "p_I")
    for (t in names(P3D)) d2[[paste0("I_", t)]] <- rej(p3d[[P3D[[t]]]][m]) }
}

## ---------------- 1. calibration ----------------
CAL <- list()
for (i in seq_len(nrow(SIM))) {
  b <- SIM$bench[i]; mk <- MAP[MAP$bench == b & MAP$cellkey == SIM$cellkey[i] & MAP$n == SIM$n[i], ]
  if (!nrow(mk)) next
  for (t in sub("^I_", "", Icols)) {
    s <- SIM[[paste0("I_", t)]][i]; R <- SIMN[[paste0("I_", t)]][i]; if (is.na(s) || R == 0 || is.null(mk[[t]])) next
    CAL[[length(CAL) + 1]] <- data.frame(bench = b, family = mk$family, cellkey = SIM$cellkey[i], n = SIM$n[i], test = t,
      sim = s, sim_se = sqrt(max(s * (1 - s), 1 / R) / R), loc = mk[[t]], fa = if (is.null(mk[[paste0("FA_", t)]])) NA else mk[[paste0("FA_", t)]], reps = R)
  }
}
if (HAVE_D2) for (t in sub("^I_", "", grep("^I_", names(d2), value = TRUE))) for (g in split(d2, paste(d2$n, d2$cell))) {
  ok <- !is.na(g[[paste0("I_", t)]]) & !is.na(g[[t]]); if (!any(ok)) next
  CAL[[length(CAL) + 1]] <- data.frame(bench = "d2", family = g$cell[1], cellkey = g$cell[1], n = g$n[1], test = t,
    sim = mean(g[[paste0("I_", t)]][ok]), sim_se = stats::sd(g[[t]][ok] - g[[paste0("I_", t)]][ok]) / sqrt(sum(ok)),
    loc = mean(g[[t]][ok]), fa = mean(g[[paste0("FA_", t)]][ok]), reps = sum(ok))
}
CAL <- do.call(rbind, CAL); CAL$err_loc <- CAL$loc - CAL$sim; CAL$err_fa <- CAL$fa - CAL$sim
utils::write.csv(CAL, file.path(TH, "CALIBRATION_CELLS.csv"), row.names = FALSE)
calsum <- function(d) data.frame(cells = nrow(d), mean_sim = mean(d$sim), mean_loc = mean(d$loc), mean_fa = mean(d$fa, na.rm = TRUE),
  bias_loc = mean(d$err_loc), mae_loc = mean(abs(d$err_loc)), rmse_loc = sqrt(mean(d$err_loc^2)),
  bias_fa = mean(d$err_fa, na.rm = TRUE), mae_fa = mean(abs(d$err_fa), na.rm = TRUE),
  within2se_loc = mean(abs(d$err_loc) <= 2 * d$sim_se), within2se_fa = mean(abs(d$err_fa) <= 2 * d$sim_se, na.rm = TRUE), mean_se = mean(d$sim_se))
CBN <- do.call(rbind, lapply(split(CAL, list(CAL$bench, CAL$n), drop = TRUE), function(d) cbind(d[1, c("bench", "n")], calsum(d))))
CBT <- do.call(rbind, lapply(split(CAL, list(CAL$bench, CAL$n, CAL$test), drop = TRUE), function(d) cbind(d[1, c("bench", "n", "test")], calsum(d))))
CBF <- do.call(rbind, lapply(split(CAL, list(CAL$bench, CAL$family, CAL$n), drop = TRUE), function(d) cbind(d[1, c("bench", "family", "n")], calsum(d))))
utils::write.csv(CBN, file.path(TH, "CALIBRATION_BY_N.csv"), row.names = FALSE)
utils::write.csv(CBT, file.path(TH, "CALIBRATION_BY_N_TEST.csv"), row.names = FALSE)
utils::write.csv(CBF, file.path(TH, "CALIBRATION_BY_FAMILY.csv"), row.names = FALSE)
op <- options(width = 200, digits = 3)
cat("## 1. Calibration: analytic minus simulated raw power, by benchmark and n (all tests pooled)\n"); print(CBN, row.names = FALSE)
cat("\nby test:\n"); print(CBT[order(CBT$bench, CBT$test, CBT$n), ], row.names = FALSE)
cat("\nby family:\n"); print(CBF[order(CBF$bench, CBF$family, CBF$n), ], row.names = FALSE)

## ---------------- pooled analytic power per benchmark ----------------
pooled <- function(M, cols) {
  M$benchgrp <- M$bench
  do.call(rbind, lapply(split(M, M$bench), function(d) {
    byn <- lapply(split(d, d$n), function(e) colMeans(e[intersect(cols, names(e))], na.rm = TRUE))
    rbind(data.frame(bench = d$bench[1], n = "all", t(colMeans(d[intersect(cols, names(d))], na.rm = TRUE))),
          do.call(rbind, lapply(names(byn), function(k) data.frame(bench = d$bench[1], n = k, t(byn[[k]])))))
  }))
}
## D2: families weighted equally within n (cell means over its data sets are already in MAP)
PCOLS <- c(TESTS, paste0("FA_", TESTS))
POOL <- pooled(MAP, PCOLS)
utils::write.csv(POOL, file.path(TH, "POOLED_ANALYTIC.csv"), row.names = FALSE)
cat("\n## Pooled analytic (LOC) power per benchmark\n"); print(POOL[, c("bench", "n", intersect(TESTS, names(POOL)))], row.names = FALSE)
cat("\n## Pooled analytic (FA) power per benchmark\n"); print(POOL[, c("bench", "n", intersect(paste0("FA_", TESTS), names(POOL)))], row.names = FALSE)

## ---------------- 2. decomposition ----------------
DEC_T <- c("FQ", "ST", "FQS", "AS", "PROJ", "PROJS", "LC", "P", "GPB", paste0("F", 1:5), "LB")
dec <- function(d) {
  out <- lapply(DEC_T, function(t) {
    df <- if (paste0("df_", t) %in% names(d)) d[[paste0("df_", t)]] else d[[paste0("dfe_", t)]]
    kp <- d[[paste0("kap_", t)]]; if (is.null(df) || is.null(kp) || all(is.na(kp))) return(NULL)
    data.frame(test = t, df_eff = mean(df, na.rm = TRUE), kappa = mean(kp, na.rm = TRUE),
               efficacy = mean(kp / sqrt(df), na.rm = TRUE), top3 = if (is.null(d[[paste0("top3_", t)]])) NA else mean(d[[paste0("top3_", t)]], na.rm = TRUE),
               power = if (t %in% names(d)) mean(d[[t]], na.rm = TRUE) else NA)
  })
  do.call(rbind, out)
}
DEC <- rbind_fill(list(
  cbind(bench = "liu", unit = "all", dec(MAPL)), do.call(rbind, lapply(split(MAPL, MAPL$family), function(d) cbind(bench = "liu", unit = d$family[1], dec(d)))),
  cbind(bench = "hosmer", unit = "all", dec(MAPH)), do.call(rbind, lapply(split(MAPH, MAPH$family), function(d) cbind(bench = "hosmer", unit = d$family[1], dec(d)))),
  if (HAVE_D2) cbind(bench = "d2", unit = "all", dec(MAPD)),
  if (HAVE_D2) do.call(rbind, lapply(split(MAPD, MAPD$family), function(d) cbind(bench = "d2", unit = d$family[1], dec(d))))))
utils::write.csv(DEC, file.path(TH, "DECOMPOSITION.csv"), row.names = FALSE)
cat("\n## 2. Decomposition (means over cells): df or effective df, kappa = weighted share of the departure captured,\n",
    "##    efficacy = kappa / sqrt(df) (small-signal efficiency relative to the oracle), top3 = share in the top 3 directions\n")
print(DEC, row.names = FALSE)

## ---------------- 3. room and minimax ----------------
gridmean <- function(pat, keys) {
  g <- rd(MR, pat); if (is.null(g)) return(NULL)
  if (g$bench[1] == "liu") g$cellkey <- sprintf("S%s_%s", g$group, g$cell) else g$cellkey <- g$cell
  wc <- grep("^[LF][0-9]+$", names(g), value = TRUE)
  stats::aggregate(g[wc], g[c("bench", "cellkey", "n")], mean)
}
GL <- gridmean("^liu_[1-4]_n[0-9]+_grid\\.csv$"); GH <- gridmean("^hosmer_[UB]_n[0-9]+_grid\\.csv$"); GD <- gridmean("^d2_n[0-9]+_grid\\.csv$")
nW <- nrow(WGRID)
benchpow <- function(G, ver, nsel = NULL) { if (!is.null(nsel)) G <- G[G$n %in% nsel, ]; cols <- paste0(ver, seq_len(nW)); colMeans(G[cols]) }
## a slice = which n of each benchmark enter its average: "pooled" (all n) and "small" (Liu 50, Hosmer 50, D2 200: D2 has no n = 50)
SLICES <- list(pooled = list(liu = NULL, hosmer = NULL, d2 = NULL), small = list(liu = 50, hosmer = 50, d2 = 200))
mm_slice <- function(sl, ver) {
  PW <- do.call(rbind, Filter(Negate(is.null), list(liu = if (!is.null(GL)) benchpow(GL, ver, sl$liu), hosmer = if (!is.null(GH)) benchpow(GH, ver, sl$hosmer),
                                                     d2 = if (!is.null(GD)) benchpow(GD, ver, sl$d2))))
  best <- apply(PW, 1, max); REG <- best - PW; mx <- apply(REG, 2, max); ws <- which.min(mx)
  list(PW = PW, best = best, bestw = apply(PW, 1, which.max), ws = ws, regret = REG[, ws], maxreg = mx[ws])
}
MMS <- list(); MMROWS <- list()
for (sn in names(SLICES)) for (ver in c("L", "F")) {
  m <- mm_slice(SLICES[[sn]], ver); MMS[[paste(sn, ver)]] <- m
  cat(sprintf("\n## 3b. Minimax-regret weighting over {ST, FQ, P, AS} [%s, %s]: w* = %s ; max regret %.3f\n", sn, if (ver == "L") "LOC" else "FA",
              paste(sprintf("%s %.1f", colnames(WGRID), WGRID[m$ws, ]), collapse = ", "), m$maxreg))
  for (b in rownames(m$PW)) {
    cat(sprintf("   %-7s best %.3f at (%s) | w* power %.3f (regret %.3f) | FQ alone %.3f | ST %.3f | P %.3f | AS %.3f\n", b, m$best[b],
      paste(sprintf("%.1f", WGRID[m$bestw[b], ]), collapse = ","), m$PW[b, m$ws], m$regret[b],
      m$PW[b, which(WGRID[, "FQ"] == 1)], m$PW[b, which(WGRID[, "ST"] == 1)], m$PW[b, which(WGRID[, "P"] == 1)], m$PW[b, which(WGRID[, "AS"] == 1)]))
    MMROWS[[length(MMROWS) + 1]] <- data.frame(slice = sn, version = if (ver == "L") "LOC" else "FA", bench = b,
      best_mix = m$best[b], best_w = paste(sprintf("%.1f", WGRID[m$bestw[b], ]), collapse = "/"),
      minimax_w = paste(sprintf("%.1f", WGRID[m$ws, ]), collapse = "/"), minimax_power = m$PW[b, m$ws], regret = m$regret[b], max_regret = m$maxreg,
      FQ_alone = m$PW[b, which(WGRID[, "FQ"] == 1)], ST_alone = m$PW[b, which(WGRID[, "ST"] == 1)], P_alone = m$PW[b, which(WGRID[, "P"] == 1)],
      AS_alone = m$PW[b, which(WGRID[, "AS"] == 1)])
  }
}
MMR <- do.call(rbind, MMROWS); rownames(MMR) <- NULL
utils::write.csv(MMR, file.path(TH, "MINIMAX.csv"), row.names = FALSE)
MM <- list(L = MMS[["pooled L"]], F = MMS[["pooled F"]])
BEN <- rownames(MM$L$PW)
MMT <- data.frame(WGRID, stats::setNames(as.data.frame(t(MM$L$PW)), paste0(BEN, "_loc")), stats::setNames(as.data.frame(t(MM$F$PW)), paste0(BEN, "_fa")))
MMT$maxregret_loc <- apply(MM$L$best - MM$L$PW, 2, max); MMT$maxregret_fa <- apply(MM$F$best - MM$F$PW, 2, max)
utils::write.csv(MMT, file.path(TH, "MINIMAX_GRID.csv"), row.names = FALSE)

ROOMT <- lapply(BEN, function(b) {
  P <- POOL[POOL$bench == b & POOL$n == "all", ]
  room <- switch(b, liu = c("ROOMA", "ROOMB"), hosmer = c("ROOMA", "ROOMB"), d2 = "BAYESD2")
  pr <- if (b == "d2") "PROJ" else "PROJS"
  v <- function(t, pre = "") { x <- P[[paste0(pre, t)]]; if (length(x) != 1) NA else x }
  rbind(data.frame(bench = b, version = "LOC", ORACLE = v("ORACLE"), ORACLE1S = v("ORACLE1S"), ROOM_A = v(room[1]), ROOM_B = if (length(room) > 1) v(room[2]) else NA,
                   FQ = v("FQ"), PROJ_star = v(pr), HB = v("HB"), MKH = v("MKH"), best_block_mix = MM$L$best[[b]], minimax_mix = MM$L$PW[b, MM$L$ws]),
        data.frame(bench = b, version = "FA", ORACLE = v("ORACLE", "FA_"), ORACLE1S = NA, ROOM_A = v(room[1], "FA_"), ROOM_B = if (length(room) > 1) v(room[2], "FA_") else NA,
                   FQ = v("FQ", "FA_"), PROJ_star = v(pr, "FA_"), HB = v("HB", "FA_"), MKH = v("MKH", "FA_"), best_block_mix = MM$F$best[[b]], minimax_mix = MM$F$PW[b, MM$F$ws]))
})
ROOMT <- do.call(rbind, ROOMT)
utils::write.csv(ROOMT, file.path(TH, "ROOM.csv"), row.names = FALSE)
cat("\n## 3a. The room: Bayes tests for each benchmark's own departure set against FQ and PROJ* (pooled over cells and n)\n"); print(ROOMT, row.names = FALSE)
GG <- list(liu = GL, hosmer = GH, d2 = GD)
RBN <- do.call(rbind, lapply(seq_len(nrow(POOL)), function(k) {
  P <- POOL[k, ]; b <- P$bench; G <- GG[[b]]; nn <- if (P$n == "all") NULL else as.numeric(P$n)
  pr <- if (b == "d2") "PROJ" else "PROJS"; ra <- if (b == "d2") "BAYESD2" else "ROOMA"
  g <- function(t) { x <- P[[t]]; if (length(x) != 1) NA else x }
  do.call(rbind, lapply(c("LOC", "FA"), function(ver) { pre <- if (ver == "FA") "FA_" else ""
    data.frame(bench = b, n = P$n, version = ver, ORACLE = g(paste0(pre, "ORACLE")), ROOM_A = g(paste0(pre, ra)), ROOM_B = g(paste0(pre, "ROOMB")),
               best_block_mix = max(benchpow(G, if (ver == "FA") "F" else "L", nn)), FQ = g(paste0(pre, "FQ")), PROJ_star = g(paste0(pre, pr)),
               HB = g(paste0(pre, "HB")), MKH = g(paste0(pre, "MKH"))) }))
}))
RBN$roomA_minus_FQ <- RBN$ROOM_A - RBN$FQ; RBN$roomB_minus_FQ <- RBN$ROOM_B - RBN$FQ; RBN$mix_minus_FQ <- RBN$best_block_mix - RBN$FQ
cat("\nby n (LOC and FA; ROOM_A = shape known (Liu: one-sided oracle; D2: BAYESD2), ROOM_B = sign- and covariate-agnostic):\n"); print(RBN, row.names = FALSE)
utils::write.csv(RBN, file.path(TH, "ROOM_BY_N.csv"), row.names = FALSE)

## ---------------- 5. finite-sample loss: limit (FA, and LOC) minus simulated, by test and n ----------------
FSL <- do.call(rbind, lapply(split(CAL[CAL$bench != "d2", ], list(CAL$bench[CAL$bench != "d2"], CAL$n[CAL$bench != "d2"], CAL$test[CAL$bench != "d2"]), drop = TRUE),
  function(d) data.frame(bench = d$bench[1], n = d$n[1], test = d$test[1], cells = nrow(d), sim = mean(d$sim), fa = mean(d$fa), loc = mean(d$loc),
                         loss_fa = mean(d$fa - d$sim), loss_loc = mean(d$loc - d$sim), se = sqrt(sum(d$sim_se^2)) / nrow(d), se_type = "binomial, independent cells")))
if (HAVE_D2) {
  tl <- sub("^I_", "", grep("^I_", names(d2), value = TRUE))
  FSL <- rbind(FSL, do.call(rbind, lapply(split(d2, d2$n), function(g) do.call(rbind, lapply(tl, function(t) {
    ok <- !is.na(g[[paste0("I_", t)]]) & !is.na(g[[paste0("FA_", t)]]); if (!any(ok)) return(NULL)
    df <- g[[paste0("FA_", t)]][ok] - g[[paste0("I_", t)]][ok]
    data.frame(bench = "d2", n = g$n[1], test = t, cells = sum(ok), sim = mean(g[[paste0("I_", t)]][ok]), fa = mean(g[[paste0("FA_", t)]][ok]),
               loc = mean(g[[t]][ok]), loss_fa = mean(df), loss_loc = mean(g[[t]][ok] - g[[paste0("I_", t)]][ok]), se = stats::sd(df) / sqrt(sum(ok)),
               se_type = "paired over data sets") })))))
}
FSL <- FSL[order(FSL$bench, FSL$test, FSL$n), ]
utils::write.csv(FSL, file.path(TH, "FINITE_SAMPLE_LOSS.csv"), row.names = FALSE)
cat("\n## 5. Finite-sample loss = limit power (FA; LOC beside it) minus simulated power, by test and n\n"); print(FSL, row.names = FALSE)

## ---------------- 4. small n ----------------
SN <- CAL[CAL$n %in% c(50, 100, 200), ]
SNT <- do.call(rbind, lapply(split(SN, list(SN$bench, SN$n, SN$test), drop = TRUE), function(d)
  data.frame(bench = d$bench[1], n = d$n[1], test = d$test[1], cells = nrow(d), sim = mean(d$sim), loc = mean(d$loc), fa = mean(d$fa),
             ratio_sim_loc = mean(d$sim) / mean(d$loc), cells_sim_below_loc = mean(d$err_loc > 2 * d$sim_se), cells_sim_above_loc = mean(d$err_loc < -2 * d$sim_se))))
utils::write.csv(SNT, file.path(TH, "SMALL_N.csv"), row.names = FALSE)
cat("\n## 4. Small n: simulated vs analytic, by test\n"); print(SNT[order(SNT$bench, SNT$n, SNT$test), ], row.names = FALSE)
options(op); sink()
