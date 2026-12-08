# dg21_gate.R -- the DG2.1 gate in base R (40_DG21_PLAN.md sec. 1a, arm A): penalties pi_c(d) for c in I, P, F1..F5
# from the X-only design summary d (dg21_gate_input()). The R twin of dg21_train.py's Gate; dg21_check.R proves they
# agree.
#   dg21_load_gate(dir)        weights exported by dg21_train.py export
#   dg21_gate_pen(g, d)        softplus(l3 relu(l2 relu(l1 ((d - d_mean) / d_sd)))), named I, P, F1..F5
#   dg21_pen_bar(gates, d)     DG2.1-G's penalties: the mean of the seeds' penalty vectors (plan sec. 3a)

DG21_PEN_NAMES <- c("I", "P", "F1", "F2", "F3", "F4", "F5")

dg21_read_tensor <- function(file) {
  L <- readLines(file); dims <- as.integer(strsplit(L[1], " ")[[1]]); v <- as.numeric(L[-1])
  if (length(dims) == 1L) return(v)
  matrix(v, dims[1], dims[2], byrow = TRUE)                  # torch Linear weight: out x in, row-major
}
dg21_load_gate <- function(dir) {
  nm <- sub("\\.txt$", "", list.files(dir, "\\.txt$"))
  stats::setNames(lapply(file.path(dir, paste0(nm, ".txt")), dg21_read_tensor), nm)
}
dg21_softplus <- function(x) ifelse(x > 20, x, log1p(exp(pmin(x, 20))))   # torch's softplus (threshold 20)
dg21_gate_pen <- function(g, d) {
  x <- (as.numeric(d) - g$d_mean) / g$d_sd
  h <- pmax(drop(g$l1_w %*% x) + g$l1_b, 0)
  h <- pmax(drop(g$l2_w %*% h) + g$l2_b, 0)
  stats::setNames(dg21_softplus(drop(g$l3_w %*% h) + g$l3_b), DG21_PEN_NAMES)
}
dg21_pen_bar <- function(gates, d) Reduce(`+`, lapply(gates, dg21_gate_pen, d = d)) / length(gates)
