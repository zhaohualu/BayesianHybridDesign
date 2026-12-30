library(BayesianHybridDesign)

counts <- cbind(c(4, 6, 7), c(3, 5, 4))
for (tail_flag in c(FALSE, TRUE)) {
  rule <- RBesT::decision2S(0.90, 0, lower.tail = tail_flag)
  result <- runSAM(
    if.prior = RBesT::mixbeta(c(1, 3, 7)), theta.h = 0.3,
    nf.prior = RBesT::mixbeta(c(1, 1, 1)), method.w = "LRT",
    delta = 0.1, n = 10, n.t = 10, decision = rule,
    ntrial = nrow(counts), if.MAP = TRUE, weight = 0.5,
    theta = 0.3, theta.t = 0.5, datamat = counts
  )
  for (field in c("res_SAM_dist", "res_rMAP_dist", "res_Non_dist")) {
    distances <- result[[field]]
    stopifnot(is.numeric(distances), length(distances) == nrow(counts),
              is.finite(quantile(distances, 0.90, type = 3)))
  }
}
