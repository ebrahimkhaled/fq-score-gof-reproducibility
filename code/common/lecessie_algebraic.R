## Exact algebraic rewrite of gof_lecessie. NO approximation -- three identities:
##  (I)  R.cor = (I-H)'R(I-H) is SYMMETRIC, and H = (VX)(X'VX)^-1 X' has rank p.
##       Expand R.cor = R - H'R - RH + H'RH using the low-rank factors -> O(N^2 p), not O(N^3).
##  (II) tr(R.tmp^2) with R.tmp[i,j] = R.cor[i,j]*mu2[j] and R.cor symmetric
##       = sum_{ij} R.cor[i,j]^2 mu2[i] mu2[j] = mu2' (R.cor o R.cor) mu2   -> O(N^2), not O(N^3).
## (III) diag(R.cor) needs no full product either, but R.cor is needed for (II), so keep it.
lc_fast <- function(y, ph, X, covs) {
  N <- length(y); resids <- y - ph
  dlist <- lapply(covs, function(x) as.numeric(0.5 * (stats::dist(scale(x)))^2))
  dm <- matrix(0, N, N)
  dm[lower.tri(dm)] <- sqrt(rowSums(as.data.frame(dlist)))
  dm <- dm + t(dm)
  R  <- pmax(1 - dm / mean(dm), 0)
  Q.raw <- sum(as.numeric(resids %*% R) * resids)
  mu2 <- ph * (1 - ph)
  A  <- mu2 * X                      # V X            (N x p)
  Bm <- solve(crossprod(X, A))       # (X'VX)^-1      (p x p)
  ## H = A Bm X' ; H' = X Bm' A'
  RA  <- R %*% A                     # N x p          O(N^2 p)
  AtR <- t(RA)                       # p x N  (R symmetric => A'R = (RA)')
  XB  <- X %*% Bm                    # N x p
  XBt <- X %*% t(Bm)
  HtR <- XBt %*% AtR                 # H'R            O(N^2 p)
  RH  <- RA %*% t(XB)                # R H            O(N^2 p)
  HtRH<- XBt %*% (AtR %*% A) %*% t(XB)
  R.cor <- R - HtR - RH + HtRH
  R.cor <- (R.cor + t(R.cor)) / 2    # enforce the symmetry the algebra guarantees
  dR  <- diag(R.cor)
  E.Q <- sum(dR * mu2)
  mu4 <- mu2 * (1 - 3 * mu2)
  VarQ1 <- sum(dR^2 * (mu4 - 3 * mu2^2))
  VarQ2 <- 2 * as.numeric(mu2 %*% (R.cor * R.cor) %*% mu2)   # identity (II)
  VarQ  <- VarQ1 + VarQ2
  if (!is.finite(VarQ) || VarQ <= 0) return(c(stat=NA, df=NA, p=NA))
  Test <- Q.raw * 2 * E.Q / VarQ; df <- 2 * E.Q^2 / VarQ
  c(stat=Test, df=df, p=stats::pchisq(Test, df, lower.tail=FALSE))
}

lc_ref <- function(y, ph, X, covs) {   # the package version, verbatim
  N <- length(y); resids <- y - ph
  dlist <- lapply(covs, function(x) as.numeric(0.5 * (stats::dist(scale(x)))^2))
  dist.mat <- matrix(0, N, N)
  dist.mat[lower.tri(dist.mat)] <- sqrt(rowSums(as.data.frame(dlist)))
  dist.mat <- dist.mat + t(dist.mat)
  R.raw <- pmax(1 - dist.mat / mean(dist.mat), 0)
  Q.raw <- sum(as.numeric(resids %*% R.raw) * resids)
  mu2 <- ph * (1 - ph)
  hat <- (mu2 * X) %*% solve(crossprod(X, mu2 * X)) %*% t(X)
  IH  <- diag(N) - hat
  R.cor <- crossprod(IH, R.raw %*% IH)
  E.Q <- sum(diag(R.cor) * mu2)
  mu4 <- mu2 * (1 - 3 * mu2)
  VarQ1 <- sum(diag(R.cor)^2 * (mu4 - 3 * mu2^2))
  R.tmp <- R.cor * rep(mu2, each = N)
  VarQ2 <- 2 * sum(diag(R.tmp %*% R.tmp))
  VarQ  <- VarQ1 + VarQ2
  if (!is.finite(VarQ) || VarQ <= 0) return(c(stat=NA, df=NA, p=NA))
  Test <- Q.raw * 2 * E.Q / VarQ; df <- 2 * E.Q^2 / VarQ
  c(stat=Test, df=df, p=stats::pchisq(Test, df, lower.tail=FALSE))
}

## ---- verify identical on many random datasets, at several n ----
set.seed(11)
worst <- 0
for (n in c(100, 200, 500)) for (k in 1:25) {
  x1 <- runif(n,-3,3); x2 <- rnorm(n); eta <- 0.3+0.8*x1-0.5*x2
  y  <- rbinom(n,1,plogis(eta)); d <- data.frame(y,x1,x2)
  f  <- suppressWarnings(glm(y~x1+x2, data=d, family=binomial()))
  X  <- model.matrix(f); ph <- as.numeric(fitted(f)); covs <- d[,c("x1","x2")]
  a <- lc_ref(y, ph, X, covs); b <- lc_fast(y, ph, X, covs)
  rel <- max(abs(a-b) / pmax(abs(a), 1e-300), na.rm=TRUE)
  worst <- max(worst, rel)
}
cat(sprintf("max RELATIVE difference over 75 datasets (n=100/200/500): %.3e\n", worst))

## ---- speed ----
set.seed(2); n <- 200
x1 <- runif(n,-3,3); x2 <- rnorm(n); y <- rbinom(n,1,plogis(0.3+0.8*x1-0.5*x2))
d <- data.frame(y,x1,x2); f <- suppressWarnings(glm(y~x1+x2,data=d,family=binomial()))
X <- model.matrix(f); ph <- as.numeric(fitted(f)); covs <- d[,c("x1","x2")]
for (i in 1:20) { lc_ref(y,ph,X,covs); lc_fast(y,ph,X,covs) }
t0<-Sys.time(); for(i in 1:100) lc_ref (y,ph,X,covs); r1<-as.numeric(difftime(Sys.time(),t0,units="secs"))*10
t0<-Sys.time(); for(i in 1:100) lc_fast(y,ph,X,covs); r2<-as.numeric(difftime(Sys.time(),t0,units="secs"))*10
cat(sprintf("n=200: package %.2f ms | algebraic %.2f ms | speedup %.1fx\n", r1, r2, r1/r2))
