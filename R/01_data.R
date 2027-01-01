################################################################################
# 01_data.R  analysis set
# Input : data_derived/jan1/clean.rds (from R/00_clean.R) and df.xlsx
# Output: data_derived/jan1/analysis.rds, tables/flow.csv, tables/channel_ascertainment.csv
################################################################################
source("/Users/apple/Desktop/sefa/Jan1/R/00_lib.R")
suppressPackageStartupMessages(library(readxl))
dir.create(DER, showWarnings = FALSE, recursive = TRUE)

a   <- as.data.frame(readRDS(file.path(DER, "clean.rds")))
raw <- as.data.frame(suppressMessages(read_excel(file.path(ROOT, "df.xlsx"), .name_repair = "minimal")))
nm  <- names(raw); col <- function(x) raw[[which(nm == x)[1]]]
ix  <- match(a$id, as.integer(col("Valid")))
stopifnot(!anyNA(ix), all(as.integer(col("Operation success")[ix] == "Not successful") == a$y_fail))

a$retro      <- as.integer(col("Retrograde Approach Used"))[ix]
a$investment <- as.integer(col("Investment procedure"))[ix]
sten <- as.character(col("Final stenosis(%)"))[ix]; timi <- as.character(col("Final runoff"))[ix]
a$contradict <- as.integer(a$y_fail == 1 & timi == "TIMI3" & sten %in% c("<10", "10-20", "20-30"))
a$excluded   <- as.integer(a$investment == 1 | a$contradict == 1)
a$s1         <- as.integer(a$retro == 1 | a$y_fail == 1)   # retrograde used or failure
a$cc_raw     <- a$cc_ord
a$cc_ord     <- pmin(a$cc_ord, 2L)                          # Werner grades are CC0 to CC2; entries of 3 are coded CC2
# No patient identifier is available: centre + birth date + sex is used as a proxy
bd <- as.character(col("Birth date"))[ix]
a$pid <- ifelse(is.na(bd), paste0("u", a$id), paste(a$center, bd, a$sex_male))
a$complete_main <- complete.cases(a[, c("age", "diam", "cto_len", "ostial", "calc_ord", "stump_ord",
                                        "bend45", "opac_ord", "tort_ord", "prior_cabg", "cc_ord", "ic_recorded")])

full <- a                                   # 1,466 procedures, kept for sensitivity analysis
d    <- a[a$excluded == 0, ]                # primary analysis set
saveRDS(full, file.path(DER, "full.rds")); saveRDS(d, file.path(DER, "analysis.rds"))

flow <- data.frame(
  step = c("All LAD CTO-PCI procedures", "Excluded: investment procedure",
           "Excluded: failure recorded with TIMI 3 flow and residual stenosis <30%",
           "Primary analysis set", "Complete records for all model predictors",
           "Collateral grade entered as 3, coded CC2"),
  n = c(nrow(full), sum(full$investment == 1), sum(full$contradict == 1 & full$investment == 0),
        nrow(d), sum(d$complete_main), sum(d$cc_raw == 3, na.rm = TRUE)),
  failures = c(sum(full$y_fail), sum(full$y_fail[full$investment == 1]),
               sum(full$y_fail[full$contradict == 1 & full$investment == 0]),
               sum(d$y_fail), sum(d$y_fail[d$complete_main]), NA))
write.csv(flow, file.path(TAB, "flow.csv"), row.names = FALSE)

by_center <- do.call(rbind, lapply(levels(d$center), function(k) {
  x <- d[d$center == k, ]
  data.frame(center = k, n = nrow(x), failures = sum(x$y_fail), rate = mean(x$y_fail),
             year_min = min(x$op_year, na.rm = TRUE), year_max = max(x$op_year, na.rm = TRUE),
             retro_used = sum(x$retro), complete = sum(x$complete_main))
}))
write.csv(by_center, file.path(TAB, "center_summary.csv"), row.names = FALSE)

# Recording of channel-level fields by procedural pathway (primary analysis set)
d$path <- factor(ifelse(d$retro == 1, "Retrograde used",
                 ifelse(d$y_fail == 1, "No retrograde, failed", "No retrograde, successful")),
                 levels = c("No retrograde, successful", "No retrograde, failed", "Retrograde used"))
asc <- do.call(rbind, lapply(levels(d$path), function(p) {
  x <- d[d$path == p, ]
  data.frame(pathway = p, n = nrow(x),
             cork_pos = sum(x$cork == 1), rev_pos = sum(x$rev_bend == 1, na.rm = TRUE),
             rev_missing = sum(is.na(x$rev_bend)), cont_pos = sum(x$cont_bend == 1, na.rm = TRUE),
             cont_missing = sum(is.na(x$cont_bend)), ic_unfavourable = sum(x$ic_recorded == 0))
}))
write.csv(asc, file.path(TAB, "channel_ascertainment.csv"), row.names = FALSE)
small <- d$center %in% paste0("Center-", 3:6)
asc_c <- aggregate(cbind(n = 1, cork_pos = d$cork) ~ path + grp,
                   data = data.frame(path = d$path, grp = ifelse(small, "Four smaller centres", as.character(d$center))), sum)
write.csv(asc_c, file.path(TAB, "channel_ascertainment_by_center.csv"), row.names = FALSE)

# Interventional collateral item by recorded corkscrew morphology
ick <- expand.grid(corkscrew = 0:1, ic_favourable = 0:1)
ick$n <- mapply(function(k, i) sum(d$cork == k & d$ic_recorded == i), ick$corkscrew, ick$ic_favourable)
ick$failures <- mapply(function(k, i) sum(d$y_fail[d$cork == k & d$ic_recorded == i]), ick$corkscrew, ick$ic_favourable)
write.csv(ick, file.path(TAB, "ic_by_corkscrew.csv"), row.names = FALSE)

miss <- data.frame(variable = c("age", "diam", "cto_len", "ostial", "calc_ord", "stump_ord", "bend45", "opac_ord",
                                "tort_ord", "prior_cabg", "cc_ord", "ic_recorded"))
miss$n_missing <- sapply(miss$variable, function(v) sum(is.na(d[[v]])))
miss$pct <- round(100 * miss$n_missing / nrow(d), 1)
miss$pct_in_failures  <- sapply(miss$variable, function(v) round(100 * mean(is.na(d[[v]][d$y_fail == 1])), 1))
miss$pct_in_successes <- sapply(miss$variable, function(v) round(100 * mean(is.na(d[[v]][d$y_fail == 0])), 1))
write.csv(miss, file.path(TAB, "missing.csv"), row.names = FALSE)
tp <- table(d$pid)
write.csv(data.frame(proxy_patients = length(tp), proxy_with_repeat = sum(tp > 1),
                     procedures_in_repeats = sum(tp[tp > 1]), max_per_proxy = max(tp)),
          file.path(TAB, "repeat_procedures.csv"), row.names = FALSE)
print(flow); print(by_center); print(asc); print(miss)
