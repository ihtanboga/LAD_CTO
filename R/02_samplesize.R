################################################################################
# 02_samplesize.R  Riley criteria: parameter budget for the primary analysis set
################################################################################
source("/Users/apple/Desktop/sefa/Nov15/R/00_lib.R")
suppressPackageStartupMessages(library(pmsampsize))
d <- readRDS(file.path(DER, "analysis.rds")); n <- nrow(d); prev <- mean(d$y_fail)
res <- do.call(rbind, lapply(c(.70, .72, .75, .78), function(C) {
  p <- 1
  repeat {
    s <- pmsampsize(type = "b", cstatistic = C, parameters = p + 1, prevalence = prev, shrinkage = .90, seed = 123)
    if (s$sample_size > n || p > 40) break
    p <- p + 1
  }
  sm <- pmsampsize(type = "b", cstatistic = C, parameters = length(X_MAIN), prevalence = prev, shrinkage = .90, seed = 123)
  data.frame(C = C, max_parameters = p, n_required_main = sm$sample_size,
             events_required_main = ceiling(sm$sample_size * prev), R2cs = round(sm$rsquared, 3))
}))
res$n_available <- n; res$events_available <- sum(d$y_fail)
write.csv(res, file.path(TAB, "samplesize.csv"), row.names = FALSE); print(res)
