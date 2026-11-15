################################################################################
# 03_final_model.R  final model on the full primary analysis set
# Output: data_derived/nov15/final.rds, tables/model_coefficients.csv, tables/staged_coefficients.csv
################################################################################
source("/Users/apple/Desktop/sefa/Nov15/R/00_lib.R")
d   <- readRDS(file.path(DER, "analysis.rds"))
imp <- run_mice(d, m = 20, maxit = 15, use_center = TRUE, seed = 20261115)
sets <- imputed_sets(imp, d, d$y_fail)
fit  <- fit_pooled(sets, d$y_fail, X_MAIN)
nocc <- fit_pooled(sets, d$y_fail, X_NOCC)
icf  <- fit_pooled(sets, d$y_fail, X_IC)
prev <- fit_pooled(sets, d$y_fail, X_PREV)
s1   <- fit_pooled(sets, d$s1, X_S1)
s2   <- fit_pooled(lapply(sets, function(x) x[d$s1 == 1, ]), d$y_fail[d$s1 == 1], X_S2)
lp   <- lp_mean(fit, sets)
# Reference predictions as at the time of use: predictors imputed without the outcome
dd   <- rbind(d, d); te <- rep(c(FALSE, TRUE), each = nrow(d))
im0  <- run_mice(dd, test = te, m = 20, maxit = 15, use_center = TRUE, seed = 20261116)
lp0  <- lp_mean(fit, lapply(imputed_sets(im0, dd, dd$y_fail), function(x) x[te, ]))
saveRDS(list(sets = sets, fit = fit, nocc = nocc, ic = icf, prev = prev, s1 = s1, s2 = s2, lp = lp, lp_masked = lp0),
        file.path(DER, "final.rds"))

lab <- c(Intercept = "Intercept", age = "Age, per year", diam = "Vessel diameter, per mm (linear term)",
         diam_s2 = "Vessel diameter, spline term",
         cto_len = "CTO length, per mm (linear term)", len_s2 = "CTO length, spline term",
         ostial = "Ostial location", calc_sev = "Severe calcification",
         stump_blunt = "Blunt stump (vs tapered)", stump_none = "No stump (vs tapered)",
         bend45 = "In-lesion bend >=45 degrees", opac_poor = "Poor distal opacification",
         tort_ms = "Moderate or severe proximal tortuosity", prior_cabg = "Previous CABG",
         cc2 = "Collateral connection grade CC2 (vs CC0 or CC1)",
         cc_ord = "Collateral connection grade, per grade (CC0 to CC2)",
         ic_abs = "No interventional collateral recorded")
ctab <- function(f) data.frame(term = names(f$coef), label = lab[names(f$coef)], beta = f$coef, se = f$se,
                               OR = exp(f$coef), lo = exp(f$coef - 1.96 * f$se), hi = exp(f$coef + 1.96 * f$se),
                               row.names = NULL)
ct <- ctab(fit); ct[ct$term %in% c("Intercept", "cto_len", "len_s2", "diam", "diam_s2"), c("OR", "lo", "hi")] <- NA
# Spline contrasts (per imputation, Rubin pooled)
fl <- lapply(sets, fit_lrm, y = d$y_fail, vars = X_MAIN, penalty = fit$penalty)
contrast <- function(v1, v0, knots, tm, term, label) {
  L  <- function(v) c(v, as.numeric(rcspline.eval(v, knots = knots, inclx = FALSE, norm = 2)))
  cv <- L(v1) - L(v0)
  q  <- sapply(fl, function(f) sum(coef(f)[tm] * cv))
  u  <- sapply(fl, function(f) as.numeric(t(cv) %*% vcov(f)[tm, tm] %*% cv))
  se <- sqrt(mean(u) + (1 + 1 / length(q)) * var(q))
  data.frame(term = term, label = label, beta = mean(q), se = se, OR = exp(mean(q)),
             lo = exp(mean(q) - 1.96 * se), hi = exp(mean(q) + 1.96 * se))
}
ct <- rbind(ct, contrast(40, 15, KNOTS, c("cto_len", "len_s2"), "len_40v15", "CTO length, 40 mm vs 15 mm"),
                contrast(3.5, 2.5, KNOTS_D, c("diam", "diam_s2"), "diam_35v25", "Vessel diameter, 3.5 mm vs 2.5 mm"))
write.csv(ct, file.path(TAB, "model_coefficients.csv"), row.names = FALSE)
write.csv(rbind(cbind(stage = "Stage 1: retrograde used or failure", ctab(s1)),
                cbind(stage = "Stage 2: failure among stage 1 events", ctab(s2))),
          file.path(TAB, "staged_coefficients.csv"), row.names = FALSE)
write.csv(ctab(icf), file.path(TAB, "ic_model_coefficients.csv"), row.names = FALSE)
ml <- list(Main = fit, `Without CC grade` = nocc, `With interventional collateral item` = icf,
           `Earlier specification` = prev, `Staged, stage 1` = s1, `Staged, stage 2` = s2)
info <- data.frame(model = names(ml), parameters = sapply(ml, function(f) length(f$vars)),
                   n = c(rep(nrow(d), 5), sum(d$s1)),
                   events = c(rep(sum(d$y_fail), 4), sum(d$s1), sum(d$y_fail[d$s1 == 1])),
                   penalty = sapply(ml, `[[`, "penalty"), effective_df = sapply(ml, `[[`, "edf"),
                   penalty_failures = sapply(ml, `[[`, "pen_fail"), row.names = NULL)
write.csv(info, file.path(TAB, "model_info.csv"), row.names = FALSE)
app <- perf(d$y_fail, lp)
write.csv(data.frame(measure = names(app), apparent = app), file.path(TAB, "apparent.csv"), row.names = FALSE)
print(ct, digits = 3); print(info); print(round(app, 3)); print(table(fit$pen_by_imp))
