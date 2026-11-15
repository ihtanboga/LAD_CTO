################################################################################
# 04_validate.R  internal-external (3 clusters), leave-one-centre-out (6 centres),
#                temporal validation; supplementary channel-field model
################################################################################
source("/Users/apple/Desktop/sefa/Nov15/R/00_lib.R")
d <- readRDS(file.path(DER, "analysis.rds"))
iecv <- run_splits(d, splits_iecv3(d));                saveRDS(iecv, file.path(DER, "val_iecv3.rds"))
loco <- run_splits(d, splits_loco6(d));                saveRDS(loco, file.path(DER, "val_loco6.rds"))
temp <- run_splits(d, list(list(test = d$op_year > 2022, label = "Temporal")))
saveRDS(temp, file.path(DER, "val_temporal.rds"))
ext  <- run_splits(d, splits_iecv3(d), extended = TRUE); saveRDS(ext, file.path(DER, "val_extended.rds"))
cat("validation done\n")
