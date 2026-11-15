################################################################################
# 06_sensitivity.R  sensitivity analyses (3-cluster internal-external validation)
################################################################################
source("/Users/apple/Desktop/sefa/Nov15/R/00_lib.R")
d <- readRDS(file.path(DER, "analysis.rds")); full <- readRDS(file.path(DER, "full.rds"))
out <- list()
out$all1466 <- run_splits(full, splits_iecv3(full))                       # 15 exclusions restored
w <- full[!is.na(full$wire_cross_fail) & full$excluded == 0, ]            # wire-crossing failure only
out$wire <- run_splits(w, splits_iecv3(w), yvar = "wire_cross_fail")
out$wire$pred$y <- w$wire_cross_fail[match(out$wire$pred$id, w$id)]
r <- d[d$op_year >= 2019, ]                                               # contemporary cohort
out$y2019 <- run_splits(r, splits_iecv3(r))
o <- d[order(d$op_date), ]; o <- o[!duplicated(o$pid), ]                   # first procedure per proxy patient
out$first <- run_splits(o, splits_iecv3(o))
saveRDS(out, file.path(DER, "sensitivity.rds")); cat("sensitivity done\n")
