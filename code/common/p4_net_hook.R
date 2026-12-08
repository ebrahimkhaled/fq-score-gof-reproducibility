# p4_net_hook.R -- the DeepGOF-2 network (DG2-ens) as the NET arm of P4 (36_P4_PLAN.md).
# Sourced once per worker by p4_run.R; defines NET_STAT(X, y, fit) -> one number, larger = more misfit.
#   X    the fitted design without intercept (n x p)
#   y    0/1 outcomes of this fit (observed or refit)
#   fit  list(coefficients = c(intercept, slopes), fitted.values)
# The statistic is the mean of the three seeds' outputs, exactly as dg2_run.R computes DG2-ens (dg2_features.R:
# dg2_prep, dg2_fit, dg2_forward). The X-only part (dg2_prep) is cached for the last X seen, so the 200 calls of one
# data set build it once. Handling outside the training prior (decided here, before any P4 result):
#   * a constant column (max = min) is aliased with the intercept: it is dropped with its coefficient;
#   * a non-finite (aliased) coefficient counts as 0, as glm's own predictions treat it;
#   * any failure or non-finite output returns NA (p4_run.R scores NA as +Inf).
# p > 10 (outside the training range) runs unchanged: the network is permutation invariant over any number of tokens.
#
# Weights: results/dg2/weights/seed{3201,3202,3203}/*.txt, the weights 33_DEEPGOF2_NETWORK_PILOT.md evaluates.
# sha256 (checked at source time; a mismatch stops):
#   seed3201/alpha.txt    298dd248c22bfe71f0344f40dcb40746f69f5a68b2641e491cf73139fb5ec39b
#   seed3201/beta.txt     50a5be3aab1e9e7f90009054445bd72cecf5c3e7952a68bc8c89aa07dcded85b
#   seed3201/cov1_b.txt   652a1b8a88af815bd99e2b61cfd58c3ac9efa0f1667cfe7c4ee281fd7d7c584a
#   seed3201/cov1_w.txt   7f0e7e6a2c2a5be4ce54279f5e8174f5d615de03c5db12372a3f4753f6814beb
#   seed3201/cov2_b.txt   d3dc18360757d7e9aa0dbd43f22fa726176bb95db5427d40b9b8e36974b66baa
#   seed3201/cov2_w.txt   1e48a633ee31e607e7538726a8aca500125cdf9e5727be95afe066fbcb8e94e8
#   seed3201/pair1_b.txt  8e1fc4bbfc6ba7bdb794fac07d7b7f8bd74b87c53250e86b66ddc9610c1c7577
#   seed3201/pair1_w.txt  e2bd2b6fd3f18856e0d5b50c63df56f696b8dc83a425ef00b8a02b305241adee
#   seed3201/pair2_b.txt  1183c688c327348f4c97103113a378e20c00c2f3d4029da78e9efc10b74bfe4f
#   seed3201/pair2_w.txt  0b52558b4d8ec94b173e87e24c4b9cf611d4e84162b1550ce9abfbd5b3597c87
#   seed3201/rho1_b.txt   e0ef961797bb6ddc26885bd0544b599a6335ff9fa62f0ba0892cdb0c2a8a2f9e
#   seed3201/rho1_w.txt   ed3db736972b6c9fecd1566520567738c1d3e43bccbaed1bd69ccc48a3c18fb0
#   seed3201/rho2_b.txt   3ab587a1fd2a47d6420fd8105fff62620cf8bc18dc1628119da7581b208bf3cf
#   seed3201/rho2_w.txt   9513708c3a6a9a7ee37fd41fea250bcd29c243ffe1cc446aa15cf94babdf6a05
#   seed3201/rho3_b.txt   c2a350391aee54efef3a4c2e81d74bf673643e27c1d3ac5107efea08578bc897
#   seed3201/rho3_w.txt   a3e5df7e85ee39103056f811c3eccea378bc4a96eadb582105a1f78589da748b
#   seed3202/alpha.txt    e9a2aa1dae8e569e6ab5e4f30a5a039c87d306e468cf098f281890cea989e342
#   seed3202/beta.txt     91e6c35eac742268cd5adc473ab9e4a3b1274dedd7c1be24f2644fd7c4731946
#   seed3202/cov1_b.txt   6f3edade076b8c91332b8025cf0622d415cd713abcbaeb890c73fc49dad1631f
#   seed3202/cov1_w.txt   825086a81f95e2134f9a511f0c5257bc9d9de953e2bd16136533776c6c7314f8
#   seed3202/cov2_b.txt   1cfe9705c095cb10e40e15c2079d642e2caa4222e5a8063af791d5ab1524661f
#   seed3202/cov2_w.txt   f5451195995ba790f27913c824f5ece887c646561424247475fb03bab5cbd23f
#   seed3202/pair1_b.txt  da62b66e99c62b63edaddcc06d2e9f84b27fbc7fec5ddda557accd9269170d78
#   seed3202/pair1_w.txt  8293d9a93a5d8347dee17dfd36497a5e9b32f57d6c4beef7d5469ee8aa059e06
#   seed3202/pair2_b.txt  7f30a789e6389a109743641a739a1f4826732941c9c950475d44bb7ad9b0a09c
#   seed3202/pair2_w.txt  496d3a342e3bebcfb5e87707cff6cdb5d4da88a9e8c2cdfa46387e83605a9b39
#   seed3202/rho1_b.txt   fe75656afc783ee0b303c2fa65b957c1b33d41cde5aa1ca04ed771f19682551c
#   seed3202/rho1_w.txt   9c3c8f2de67ba9e5ce6f5059985aa35c38f2790d0b923cb970c178b1793afc0c
#   seed3202/rho2_b.txt   6a4265451ac0bf1844341a20888e6cf2b1a5a895c8d859ea362dfe5af3ea6976
#   seed3202/rho2_w.txt   d2a30f6e9d35e4177a9b2709eba233625079ab5683ef1865680db3e90df72cb5
#   seed3202/rho3_b.txt   08faa5ebb2547b8100127b571fda2e2ecbffa21c94d35ab1de56231be4f1cf92
#   seed3202/rho3_w.txt   0d751d3e299259b95d2dbd4bdcbbde565f64b71fa7dac2bff586baa48be988ab
#   seed3203/alpha.txt    19d17718f00bfd80dfcbf80190434b9fb0ed25200c440a0c0aa13ab91083fcb6
#   seed3203/beta.txt     59a28ca0568dc581a5d806f27cc9c8c76349dc57badb554bcd522910c6b299af
#   seed3203/cov1_b.txt   2c41cccae495ad8f1324a8bb785b45e756f4ab2c08daba232c9f521338c133e6
#   seed3203/cov1_w.txt   8534c6f5d113d100a4fb8ae060bc4f308ff5af988ef516efeb017682bf692d2c
#   seed3203/cov2_b.txt   860efabe7b209f0174ddbb09d02e0275094e18100c39735d639dd287e7ead4df
#   seed3203/cov2_w.txt   ed8b5f42587b7260bfd3f67ef3b4cabd55e2694e75a44eca87998285dac50ce8
#   seed3203/pair1_b.txt  8e482f451ee90bc815664556ce17653a23fb8a897cd2848c3a4ae0ee79823a73
#   seed3203/pair1_w.txt  76e0c72d8af2568ca73ef9f16fe1f6a952816edbd5f9bbc7f6d23c94b5806cbd
#   seed3203/pair2_b.txt  436724477c9832d8859197fe4af6a9ea9e317fa6f5be1e9afc9ff2fd21a72a0a
#   seed3203/pair2_w.txt  9a99fe074a806ddfffa67fe99cefa77a96f4890c0cdb0fe33c263276729b500d
#   seed3203/rho1_b.txt   77b340b11ccdfb4c152ddb8c17d54ae5c4abda5626159eadee94b209e3e8b3b1
#   seed3203/rho1_w.txt   ddfb6d2747f7135a83e0bcacb523730684651539477b034ce28f745abe15de67
#   seed3203/rho2_b.txt   f2486c6be70b663ebaf975b6beb111db95d0bcafed8b6e3eac2a40cbd981568d
#   seed3203/rho2_w.txt   e6c2d868517a0ff5b4c2ff841ef0a41b6a33db20cc48e5a210175083552ce699
#   seed3203/rho3_b.txt   79b26df376701c9a7550a86ceeb51514906d8b9fe23404597ae14221e35f8289
#   seed3203/rho3_w.txt   8950bbb974de387e17bfc8f17d769fa50cf39e94485c7cacb88d7ee67fae7ee9

source(file.path(HERE, "code", "common", "dg2_features.R"))

.DG2_HOOK <- local({
  wd <- file.path(HERE, "results", "dg2", "weights")
  hook_file <- file.path(HERE, "code", "common", "p4_net_hook.R")
  L <- grep("^#   seed320[1-3]/", readLines(hook_file), value = TRUE)
  expected <- stats::setNames(sub(".* ", "", L), sub("^#   (\\S+).*", "\\1", L))
  got <- vapply(names(expected), function(f) digest::digest(file = file.path(wd, f), algo = "sha256"), "")
  if (length(expected) != 48L || !all(got == expected)) stop("p4_net_hook.R: weight files differ from the recorded sha256")
  e <- new.env()
  e$nets <- lapply(c(3201L, 3202L, 3203L), function(s) dg2_load_net(file.path(wd, paste0("seed", s))))
  e$X <- NULL; e$pre <- NULL; e$keep <- NULL
  e
})

NET_STAT <- function(X, y, fit) {
  e <- .DG2_HOOK
  X <- as.matrix(X); storage.mode(X) <- "double"; dimnames(X) <- NULL
  if (is.null(e$X) || !identical(e$X, X)) {
    e$keep <- apply(X, 2, function(v) all(is.finite(v)) && max(v) > min(v))
    e$pre <- if (any(e$keep)) tryCatch(dg2_prep(X[, e$keep, drop = FALSE]), error = function(err) NULL) else NULL
    e$X <- X
  }
  if (is.null(e$pre)) return(NA_real_)
  beta <- as.numeric(fit$coefficients); beta[!is.finite(beta)] <- 0
  beta <- c(beta[1], beta[-1][e$keep])
  out <- tryCatch({
    f <- dg2_fit(e$pre, as.numeric(y), as.numeric(fit$fitted.values), beta)
    mean(vapply(e$nets, function(nt) dg2_forward(nt, list(f)), 0))
  }, error = function(err) NA_real_)
  if (length(out) != 1L || !is.finite(out)) NA_real_ else out
}
