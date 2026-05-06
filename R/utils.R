row_logsumexp <- function(log_mat) {
  row_max <- apply(log_mat, 1, max)
  row_max + log(rowSums(exp(log_mat - row_max)))
}

# Numerically stable softmax for log weights
row_softmax <- function(log_mat) {
  row_max <- apply(log_mat, 1, max)
  w <- exp(log_mat - row_max)
  w / rowSums(w)
}