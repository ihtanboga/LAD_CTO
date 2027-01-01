################################################################################
# 05_bootstrap.R  bootstrap of the whole pipeline (imputation, penalty, fit)
# B = 200, resampling within centre; optimism and individual prediction instability.
# Each bootstrap model is evaluated in the original procedures with their outcome masked:
# the imputation model is trained in the bootstrap sample only (mice `ignore`).
################################################################################
source("/Users/apple/Desktop/sefa/Jan1/R/00_lib.R")
d   <- readRDS(file.path(DER, "analysis.rds")); fin <- readRDS(file.path(DER, "final.rds"))
B   <- 200
one <- function(b) {
  set.seed(5000 + b)
  i    <- unlist(lapply(split(seq_len(nrow(d)), d$center), function(r) sample(r, replace = TRUE)))
  db   <- d[i, ]; comb <- rbind(db, d); test <- rep(c(FALSE, TRUE), c(nrow(db), nrow(d)))
  imp  <- run_mice(comb, test = test, m = 5, maxit = 10, use_center = TRUE, seed = 5000 + b)
  sets <- imputed_sets(imp, comb, comb$y_fail)
  tr   <- lapply(sets, function(x) x[!test, ]); te <- lapply(sets, function(x) x[test, ])
  f    <- fit_pooled(tr, db$y_fail, X_MAIN)
  f0   <- fit_pooled(tr, db$y_fail, X_NOIC)       # sensitivity: without the interventional collateral item
  lo   <- lp_mean(f, te)                         # original procedures, outcome not used
  list(app = perf(db$y_fail, lp_mean(f, tr)), test = perf(d$y_fail, lo), lp = lo, penalty = f$penalty,
       pen_fail = f$pen_fail, app0 = perf(db$y_fail, lp_mean(f0, tr)), test0 = perf(d$y_fail, lp_mean(f0, te)))
}
res <- mclapply(seq_len(B), one, mc.cores = CORES)
ok  <- sapply(res, is.list); res <- res[ok]
saveRDS(res, file.path(DER, "boot.rds"))
app0 <- perf(d$y_fail, fin$lp)
opt  <- rowMeans(sapply(res, function(r) r$app - r$test))
P    <- plogis(sapply(res, `[[`, "lp")); p0 <- plogis(fin$lp_masked)
out  <- data.frame(measure = names(app0), apparent = app0, optimism = opt, corrected = app0 - opt,
                   test_mean = rowMeans(sapply(res, `[[`, "test")))
write.csv(out, file.path(TAB, "bootstrap_optimism.csv"), row.names = FALSE)
a1 <- perf(d$y_fail, lp_mean(fin$noic, fin$sets)); o1 <- rowMeans(sapply(res, function(r) r$app0 - r$test0))
write.csv(data.frame(measure = names(a1), apparent = a1, optimism = o1, corrected = a1 - o1),
          file.path(TAB, "bootstrap_optimism_noic.csv"), row.names = FALSE)
pen  <- sapply(res, `[[`, "penalty")
inst <- data.frame(B = length(res), B_failed = sum(!ok), MAPE = mean(abs(P - p0)),
                   median_width95 = median(apply(P, 1, quantile, .975) - apply(P, 1, quantile, .025)),
                   penalty_median = median(pen), penalty_q1 = quantile(pen, .25), penalty_q3 = quantile(pen, .75),
                   penalty_failures = sum(sapply(res, `[[`, "pen_fail")))
write.csv(inst, file.path(TAB, "instability.csv"), row.names = FALSE)
saveRDS(list(p0 = p0, lo = apply(P, 1, quantile, .025), hi = apply(P, 1, quantile, .975)), file.path(DER, "instability.rds"))
print(out, digits = 3); print(inst)
