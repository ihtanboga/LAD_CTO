################################################################################
# 08b_results_docx.R  Results (sourced by 08_docx.R; uses the objects read there)
################################################################################
g  <- function(df, key, col, keycol = 1) df[[col]][df[[keycol]] == key]
pr <- function(k) pf[grepl(k, pf$validation, fixed = TRUE), ]
p3 <- pr("C3 held out"); pe <- pr("E5 held out"); pp <- pr("four smaller centres held out")
pa <- pr("all held-out clusters"); pl <- pr("Leave-one-centre-out"); pt <- pr("Temporal")
cg <- function(term) co[co$term == term, ]
orci <- function(term) { r <- cg(term); sprintf("odds ratio %s (95%% CI %s to %s)", f2(r$OR), f2(r$lo), f2(r$hi)) }
sc <- function(k) cmp[cmp$key == k, ]
dci <- function(r, v, f = f3) sprintf("%s (95%% CI %s to %s)", f(r[[v]]), f(r[[paste0(v, "_lo")]]), f(r[[paste0(v, "_hi")]]))
pv <- function(p) if (p < .001) "<0.001" else formatC(p, format = "f", digits = 3)
al <- function(k) alt[grepl(k, alt$model, fixed = TRUE), ]
se_ <- function(k) sens[grepl(k, sens$validation, fixed = TRUE), ]
a_ns <- asc[asc$pathway == "No retrograde, successful", ]; a_nf <- asc[asc$pathway == "No retrograde, failed", ]; a_r <- asc[asc$pathway == "Retrograde used", ]
sm <- ascc[ascc$grp == "Four smaller centres" & ascc$path == "No retrograde, successful", ]
nb15 <- function(mod) nbt$nb[abs(nbt$threshold - .15) < 1e-9 & nbt$model == mod]

ik <- function(k) ict[ict$key == k, ]; ici_ <- function(k, f = f3) { x <- ik(k); sprintf("%s (95%% CI %s to %s)", f(x$est), f(x$lo), f(x$hi)) }
zero <- function(r, v) if (r[[paste0(v, "_lo")]] < 0 && r[[paste0(v, "_hi")]] > 0) "included zero" else "excluded zero"
mi_ <- function(v) miss[miss$variable == v, ]
inc <- N - flow$n[5]; einc <- E - flow$failures[5]
pen_main <- g(info, "Main", "penalty")

r <- read_docx()
r <- H(r, "Results")
r <- H(r, "Study population", 2)
r <- P(r, "Between ", min(cs$year_min), " and ", max(cs$year_max), ", ", n_(flow$n[1]), " LAD CTO-PCI procedures were recorded in six centres. After exclusion of ", flow$n[2],
       " investment procedures and ", flow$n[3], " procedures with a contradictory outcome record, ", n_(N), " procedures were analysed, of which ", E, " (", f1(100 * E / N),
       "%) were technical failures. Two centres contributed ", f1(100 * sum(cs$n[1:2]) / N), "% of the procedures; the four smaller centres had ", min(cs$failures[3:6]), " to ", max(cs$failures[3:6]),
       " failures each (Table 1). A retrograde approach was used in ", pct(sum(cs$retro_used), N), " procedures. Baseline characteristics are shown in Table 2.")
r <- P(r, "All predictors were recorded in ", pct(flow$n[5], N), " procedures; missingness per predictor ranged from ", f1(min(miss$pct)), "% to ", f1(max(miss$pct)),
       "%. Missingness was related to the outcome: technical failure occurred in ", pct(flow$failures[5], flow$n[5]), " procedures with complete predictor data and in ", pct(einc, inc),
       " procedures with at least one missing predictor, and collateral connection grade was missing in ", f1(mi_("cc_ord")$pct_in_failures), "% of failed and ", f1(mi_("cc_ord")$pct_in_successes),
       "% of successful procedures (Supplementary Table S7).")
r <- H(r, "Model", 2)
r <- P(r, "The penalised model is shown in Table 3. The selected penalty factor was ", pen_main, ", corresponding to ", f1(g(info, "Main", "effective_df")),
       " effective degrees of freedom for ", length(X_MAIN), " parameters. The strongest predictors of technical failure were ostial location (", orci("ostial"), "), severe calcification (", orci("calc_sev"),
       ") and poor distal opacification (", orci("opac_poor"), "). Absence of a proximal stump (", orci("stump_none"), ") and longer occlusions (40 mm versus 15 mm, ", orci("len_40v15"),
       ") were also associated with failure. The associations of vessel diameter (3.5 mm versus 2.5 mm, ", orci("diam_35v25"), ") and of collateral connection grade (CC2 versus CC0 or CC1, ", orci("cc2"),
       ") were weak. The shapes of the associations of CTO length and vessel diameter are shown in Supplementary Figure S1 and the nomogram in Figure 4.")
r <- H(r, "Internal validation", 2)
r <- P(r, "The apparent AUC was ", f3(g(bo, "AUC", "apparent")), ". In the bootstrap, imputation, penalty selection and model fitting were repeated in each of ", ins$B,
       " samples and each model was evaluated in the original procedures without use of their outcomes. The optimism-corrected AUC was ", f3(g(bo, "AUC", "corrected")), " and the corrected calibration slope ", f2(g(bo, "slope", "corrected")),
       " (Supplementary Table S6). The median penalty factor across bootstrap samples was ", ins$penalty_median, " (interquartile range ", ins$penalty_q1, " to ", ins$penalty_q3,
       "). The mean absolute difference between individual predictions from the bootstrap models and the final model was ", f3(ins$MAPE), ", and the median width of the 95% interval of individual predictions was ", f3(ins$median_width95), ".")
r <- H(r, "Validation in held-out centres", 2)
r <- P(r, "In internal-external cross-validation the AUC was ", ci(p3$AUC, p3$AUC_lo, p3$AUC_hi), " when centre C3 was held out, ", ci(pe$AUC, pe$AUC_lo, pe$AUC_hi), " when centre E5 was held out and ",
       ci(pp$AUC, pp$AUC_lo, pp$AUC_hi), " when the four smaller centres were held out; the within-centre AUC across all held-out procedures was ", ci(pa$AUC, pa$AUC_lo, pa$AUC_hi), " (Table 4, Figure 1A).")
r <- P(r, "Calibration differed markedly between centres (Figure 2). The ratio of observed to expected failures was ", ci(p3$OE, p3$OE_lo, p3$OE_hi), " for centre C3, ", ci(pe$OE, pe$OE_lo, pe$OE_hi),
       " for centre E5 and ", ci(pp$OE, pp$OE_lo, pp$OE_hi), " for the four smaller centres. The calibration slopes within clusters were ",
       f2(p3$slope), ", ", f2(pe$slope), " and ", f2(pp$slope), "; the slope over all held-out procedures was ", ci(pa$slope, pa$slope_lo, pa$slope_hi),
       ", which also reflects centre-level miscalibration in opposite directions. Leave-one-centre-out validation across the six centres gave a within-centre AUC of ",
       ci(pl$AUC, pl$AUC_lo, pl$AUC_hi), "; centre-specific observed to expected ratios ranged from ", f2(min(cen$OE[1:6])), " to ", f2(max(cen$OE[1:6])), " (Supplementary Table S4, Supplementary Figure S2). In temporal validation (",
       n_(pt$n), " procedures after 2022, ", pt$events, " failures) the AUC was ", ci(pt$AUC, pt$AUC_lo, pt$AUC_hi), ", the calibration slope ", ci(pt$slope, pt$slope_lo, pt$slope_hi),
       " and the observed to expected ratio ", ci(pt$OE, pt$OE_lo, pt$OE_hi), ".")
r <- P(r, "Across groups of predicted risk in the held-out procedures, the observed failure rate was ", f1(100 * rg$observed[1]), "% where the mean predicted risk was ", f1(100 * rg$predicted[1]),
       "% (predicted risk below 5%) and ", f1(100 * rg$observed[4]), "% where it was ", f1(100 * rg$predicted[4]), "% (predicted risk of 20% or more); the two intermediate groups had observed rates of ",
       f1(100 * rg$observed[2]), "% and ", f1(100 * rg$observed[3]), "% (Supplementary Table S5). The model therefore ranks procedures within a centre, but its absolute risks were not transportable between centres or over time. The nomogram should not be used for absolute risk estimation in a new centre without local recalibration, at a minimum an update of the intercept.")
r <- H(r, "Comparison with existing scores", 2)
jc <- sc("JCTO"); ca <- sc("CASTLE"); pg <- sc("PROGRESS")
zz <- c(zero(jc, "dLL"), zero(ca, "dLL"), zero(jc, "dNB15"), zero(ca, "dNB15")) == "included zero"
zsum <- if (all(zz)) "All four of these confidence intervals included zero." else if (!any(zz)) "None of these confidence intervals included zero." else
  paste0(sum(zz), " of these four confidence intervals included zero (Table 5).")
r <- P(r, "In the same held-out procedures the within-centre AUC was ", ci(jc$AUC, jc$AUC_lo, jc$AUC_hi), " for the J-CTO score and ", ci(ca$AUC, ca$AUC_lo, ca$AUC_hi),
       " for the CASTLE score. The difference in AUC in favour of the present model was ", dci(jc, "dAUC"), " against J-CTO (Holm-adjusted P=", pv(jc$p_holm), ") and ", dci(ca, "dAUC"),
       " against CASTLE (Holm-adjusted P=", pv(ca$p_holm), ") (Table 5, Figure 1A). This advantage in ranking was not accompanied by a demonstrable advantage in the measures that depend on calibration. The differences in logarithmic loss were ", dci(jc, "dLL"), " and ", dci(ca, "dLL"),
       ", and the differences in net benefit at a 15% threshold were ", dci(jc, "dNB15"), " and ", dci(ca, "dNB15"), ". ", zsum, " Net benefit across thresholds is shown in Figure 3; at a threshold of 15% it was ",
       f3(nb15("LAD CTO model")), " for the model, ", f3(nb15("J-CTO")), " for J-CTO and ", f3(nb15("CASTLE")), " for CASTLE.")
r <- H(r, "Sensitivity analysis: interventional collateral item", 2)
r <- P(r, "The PROGRESS-CTO score had a within-centre AUC of ", ici_("pn"), " without its interventional collateral item and ", ici_("pi"), " with it, a gain of ", ici_("gain_p"),
       " from that single item. The present model does not contain this item. Compared with PROGRESS-CTO on the same information, that is, without the item, the difference in AUC in favour of the model was ", ici_("d_no"),
       ". When, as a sensitivity analysis only, the recorded interventional collateral item was added to the model, the odds ratio for absence of interventional collaterals was ",
       f2(icc$OR[icc$term == "ic_abs"]), " (95% CI ", f2(icc$lo[icc$term == "ic_abs"]), " to ", f2(icc$hi[icc$term == "ic_abs"]), "), the within-centre AUC of the model was ", ici_("mi"),
       " (gain ", ici_("gain_m"), "), and the difference against the complete PROGRESS-CTO score was ", ici_("d_ic"),
       " (Figure 1B, Supplementary Table S8). These figures describe what the model would have achieved with the same item; the proposed model remains the model without it.")
r <- H(r, "Secondary and sensitivity analyses", 2)
st <- al("Staged"); nc <- al("Without collateral"); ex <- al("channel-level"); pv_ <- al("Earlier specification")
r <- P(r, "The staged model did not improve on the single-equation model (within-centre AUC ", f3(st$AUC), "; difference ", dci(st, "dAUC"), "; difference in logarithmic loss ", dci(st, "dLL"),
       "). Omitting collateral connection grade gave a within-centre AUC of ", f3(nc$AUC), " (difference ", dci(nc, "dAUC"), ") and a difference in logarithmic loss of ", dci(nc, "dLL", function(x) formatC(x, format = "f", digits = 4)),
       " (negative values favour the model without collateral connection grade); collateral connection grade, which was added after the analysis plan had been frozen, therefore did not improve prediction in held-out centres. The earlier specification, with linear vessel diameter and collateral connection grade per grade, gave a within-centre AUC of ",
       f3(pv_$AUC), " (difference ", dci(pv_, "dAUC"), ") (Supplementary Table S2). Results were similar when the 15 excluded procedures were restored (AUC ",
       f3(se_("Fifteen")$AUC), "), in procedures from 2019 onwards (AUC ", f3(se_("2019")$AUC), ") and in the first procedure per proxy patient identifier (AUC ", f3(se_("First procedure")$AUC), "; ", n_(se_("First procedure")$n),
       " procedures). Discrimination was ", f3(se_("wire")$AUC), " for wire-crossing failure alone (", se_("wire")$events,
       " events) and ", f3(se_("complete")$AUC), " in held-out procedures with complete predictor data (", n_(se_("complete")$n), " procedures, ", se_("complete")$events, " failures) (Supplementary Table S3).")
r <- H(r, "Channel-level collateral fields", 2)
r <- P(r, "Corkscrew channel morphology was recorded as present in ", pct(a_r$cork_pos, a_r$n), " procedures in which a retrograde approach was used, in ", pct(a_nf$cork_pos, a_nf$n),
       " procedures that failed without a retrograde approach, and in ", pct(a_ns$cork_pos, a_ns$n), " procedures that succeeded without a retrograde approach (", sm$cork_pos, "/", sm$n,
       " in the four smaller centres). A reverse bend was recorded in ", a_r$rev_pos, " procedures with and in ", a_ns$rev_pos + a_nf$rev_pos,
       " procedures without a retrograde approach (Supplementary Table S1, Supplementary Figure S3). Adding reverse bend, continuous bends and corkscrew morphology to the model raised the within-centre AUC in held-out clusters to ",
       ci(ex$AUC, ex$AUC_lo, ex$AUC_hi), ", with an odds ratio for corkscrew morphology of ", f1(exc$OR[exc$term == "cork"]),
       " in the first development set. The fields were coded by a reader unaware of the procedural result, and the present data cannot establish why their recorded prevalence differs by pathway and, without a retrograde approach, by outcome. Until it is verified that these fields describe the pre-procedural angiogram, this result should not be interpreted as pre-procedural predictive performance.")

## Tables ----------------------------------------------------------------------
r <- body_add_break(r); r <- H(r, "Tables", 2)
r <- CAP(r, "Table 1. Procedures and technical failures by centre")
x <- cs; x$rate <- paste0(f1(100 * x$rate), "%"); x$years <- paste(x$year_min, x$year_max, sep = " to ")
x <- x[, c("center", "n", "failures", "rate", "years", "retro_used", "complete")]
names(x) <- c("Centre", "Procedures", "Failures", "Failure rate", "Years", "Retrograde approach used", "Complete predictor data")
r <- body_add_flextable(r, ft(x))
r <- P(r, ""); r <- CAP(r, "Table 2. Baseline characteristics by outcome")
x <- t1; names(x)[c(1, 5)] <- c("Characteristic", "Missing"); r <- body_add_flextable(r, ft(x))
r <- P(r, "Values are median (interquartile range) or number (percentage of non-missing values).")
r <- P(r, ""); r <- CAP(r, "Table 3. Penalised logistic regression model for technical failure")
x <- data.frame(Predictor = co$label, Coefficient = f3(co$beta), SE = f3(co$se),
                `Odds ratio (95% CI)` = ifelse(is.na(co$OR), "", sprintf("%s (%s to %s)", f2(co$OR), f2(co$lo), f2(co$hi))), check.names = FALSE)
r <- body_add_flextable(r, ft(x))
r <- P(r, "Coefficients are penalised (penalty factor ", pen_main, ") and pooled over 20 imputed data sets; confidence intervals are approximate. Linear predictor = intercept + sum of coefficient x value; binary predictors are coded 1 if present and 0 otherwise. Spline term for a variable x with knots t1 < t2 < t3: [max(x - t1, 0)^3 - max(x - t2, 0)^3 (t3 - t1)/(t3 - t2) + max(x - t3, 0)^3 (t2 - t1)/(t3 - t2)] / (t3 - t1)^2, with knots 12, 25 and 40 mm for CTO length and ",
       paste(formatC(KNOTS_D, format = "f", digits = 1), collapse = ", "), " mm for vessel diameter. Collateral connection grade: CC2 (including CC3) coded 1, CC0 or CC1 coded 0. Predicted risk = 1 / (1 + exp(-linear predictor)). Absolute risks require local recalibration.")
r <- P(r, ""); r <- CAP(r, "Table 4. Performance of the model in held-out data")
x <- data.frame(Validation = pf$validation, Procedures = pf$n, Failures = pf$events,
                `AUC (95% CI)` = sprintf("%s (%s to %s)", f2(pf$AUC), f2(pf$AUC_lo), f2(pf$AUC_hi)),
                `Calibration slope (95% CI)` = sprintf("%s (%s to %s)", f2(pf$slope), f2(pf$slope_lo), f2(pf$slope_hi)),
                `Observed/expected (95% CI)` = sprintf("%s (%s to %s)", f2(pf$OE), f2(pf$OE_lo), f2(pf$OE_hi)),
                `Calibration-in-the-large (95% CI)` = sprintf("%s (%s to %s)", f2(pf$citl), f2(pf$citl_lo), f2(pf$citl_hi)),
                ICI = f3(pf$ICI), Brier = f3(pf$Brier), `Log loss` = f3(pf$logloss), check.names = FALSE)
r <- body_add_flextable(r, ft(x))
r <- P(r, "Confidence intervals are conditional on the fitted models (resampling of held-out procedures within centre).")
r <- P(r, ""); r <- CAP(r, "Table 5. Comparison with existing scores in held-out clusters")
x <- data.frame(Score = cmp$score, `AUC (95% CI)` = sprintf("%s (%s to %s)", f2(cmp$AUC), f2(cmp$AUC_lo), f2(cmp$AUC_hi)),
                `Difference in AUC (95% CI)` = sprintf("%s (%s to %s)", f3(cmp$dAUC), f3(cmp$dAUC_lo), f3(cmp$dAUC_hi)),
                `Holm P` = ifelse(is.na(cmp$p_holm), "", sapply(cmp$p_holm, function(p) if (is.na(p)) "" else pv(p))),
                `Difference in log loss (95% CI)` = sprintf("%s (%s to %s)", f3(cmp$dLL), f3(cmp$dLL_lo), f3(cmp$dLL_hi)),
                `Difference in net benefit at 15% (95% CI)` = sprintf("%s (%s to %s)", f3(cmp$dNB15), f3(cmp$dNB15_lo), f3(cmp$dNB15_hi)), check.names = FALSE)
r <- body_add_flextable(r, ft(x))
r <- P(r, "Differences are model minus score. A positive difference in AUC or net benefit and a negative difference in logarithmic loss favour the model. J-CTO and CASTLE are the primary comparisons. The present model does not contain an interventional collateral item; the comparison with the complete PROGRESS-CTO score is addressed in a sensitivity analysis (Supplementary Table S8).")

## Supplementary tables --------------------------------------------------------
r <- body_add_break(r); r <- H(r, "Supplementary tables", 2)
r <- CAP(r, "Supplementary Table S1. Recording of channel-level collateral fields by procedural pathway")
x <- data.frame(Pathway = asc$pathway, Procedures = asc$n, `Corkscrew present` = sprintf("%d (%s%%)", asc$cork_pos, f1(100 * asc$cork_pos / asc$n)),
                `Reverse bend present / not recorded` = sprintf("%d / %d", asc$rev_pos, asc$rev_missing),
                `Continuous bends present / not recorded` = sprintf("%d / %d", asc$cont_pos, asc$cont_missing),
                `Interventional collateral unfavourable` = sprintf("%d (%s%%)", asc$ic_unfavourable, f1(100 * asc$ic_unfavourable / asc$n)), check.names = FALSE)
r <- body_add_flextable(r, ft(x))
r <- P(r, ""); r <- CAP(r, "Supplementary Table S2. Alternative model specifications in held-out clusters")
x <- data.frame(Model = alt$model, `AUC (95% CI)` = sprintf("%s (%s to %s)", f3(alt$AUC), f3(alt$AUC_lo), f3(alt$AUC_hi)), `Log loss` = f3(alt$logloss),
                `Calibration slope` = f2(alt$slope), `Observed/expected` = f2(alt$OE),
                `Difference in AUC vs main (95% CI)` = sprintf("%s (%s to %s)", f3(alt$dAUC), f3(alt$dAUC_lo), f3(alt$dAUC_hi)),
                `Difference in log loss vs main (95% CI)` = sprintf("%s (%s to %s)", formatC(alt$dLL, format = "f", digits = 4), formatC(alt$dLL_lo, format = "f", digits = 4), formatC(alt$dLL_hi, format = "f", digits = 4)), check.names = FALSE)
x[1, 6:7] <- "Reference"; r <- body_add_flextable(r, ft(x))
r <- P(r, ""); r <- CAP(r, "Supplementary Table S3. Sensitivity analyses (internal-external cross-validation, within-centre AUC)")
x <- data.frame(Analysis = sens$validation, Procedures = sens$n, Events = sens$events,
                `AUC (95% CI)` = sprintf("%s (%s to %s)", f3(sens$AUC), f3(sens$AUC_lo), f3(sens$AUC_hi)), `Calibration slope` = f2(sens$slope),
                `Observed/expected` = f2(sens$OE), check.names = FALSE)
r <- body_add_flextable(r, ft(x))
r <- P(r, ""); r <- CAP(r, "Supplementary Table S4. Calibration by centre, leave-one-centre-out validation")
x <- data.frame(Centre = cen$center, Procedures = cen$n, Failures = cen$events,
                `Observed/expected (95% CI)` = sprintf("%s (%s to %s)", f2(cen$OE), f2(cen$OE_lo), f2(cen$OE_hi)),
                `Calibration-in-the-large (95% CI)` = sprintf("%s (%s to %s)", f2(cen$citl), f2(cen$citl_lo), f2(cen$citl_hi)),
                `AUC (95% CI)` = sprintf("%s (%s to %s)", f2(cen$AUC), f2(cen$AUC_lo), f2(cen$AUC_hi)), check.names = FALSE)
r <- body_add_flextable(r, ft(x))
r <- P(r, "AUC estimates for individual smaller centres are based on 4 to 6 failures and are shown for completeness only.")
r <- P(r, ""); r <- CAP(r, "Supplementary Table S5. Observed and predicted risk by predicted risk group (held-out predictions)")
x <- data.frame(`Predicted risk` = rg$risk_group, Procedures = rg$n, Failures = rg$failures, Observed = paste0(f1(100 * rg$observed), "%"),
                `Mean predicted` = paste0(f1(100 * rg$predicted), "%"), check.names = FALSE)
r <- body_add_flextable(r, ft(x))
r <- P(r, ""); r <- CAP(r, "Supplementary Table S6. Bootstrap optimism and sample size criteria")
x <- data.frame(Measure = bo$measure, Apparent = f3(bo$apparent), Optimism = f3(bo$optimism), `Optimism-corrected` = f3(bo$corrected), check.names = FALSE)
r <- body_add_flextable(r, ft(x[bo$measure %in% c("AUC", "slope", "Brier", "logloss"), ]))
r <- P(r, "Bootstrap models were evaluated in the original procedures with predictors imputed without the outcome; optimism therefore includes the loss from imputing predictors without knowledge of the outcome.")
x <- data.frame(`Anticipated C statistic` = ss$C, `Maximum parameters for shrinkage 0.90` = ss$max_parameters,
                `Procedures required for the model` = ss$n_required_main, `Events required for the model` = ss$events_required_main, check.names = FALSE)
r <- P(r, ""); r <- body_add_flextable(r, ft(x))
r <- P(r, ""); r <- CAP(r, "Supplementary Table S7. Missing predictor values by outcome")
x <- data.frame(Predictor = miss$variable, `Missing, n` = miss$n_missing, `Missing, %` = f1(miss$pct), `Missing in failures, %` = f1(miss$pct_in_failures),
                `Missing in successes, %` = f1(miss$pct_in_successes), check.names = FALSE)
r <- body_add_flextable(r, ft(x))
r <- P(r, ""); r <- CAP(r, "Supplementary Table S8. Sensitivity analysis: interventional collateral item (within-centre AUC in held-out clusters)")
x <- data.frame(Quantity = ict$quantity, `Estimate (95% CI)` = sprintf("%s (%s to %s)", f3(ict$est), f3(ict$lo), f3(ict$hi)), check.names = FALSE)
r <- body_add_flextable(r, ft(x))
r <- P(r, "Sensitivity analysis only. The interventional collateral item is not part of the proposed model.")

## Figures ---------------------------------------------------------------------
r <- body_add_break(r); r <- H(r, "Figures", 2)
r <- IMG(r, "fig3_discrimination.png", 6.3, 4.26)
r <- CAP(r, "Figure 1. Discrimination of the model and existing scores in held-out clusters (within-centre AUC, 95% CI). Panel A: primary analysis, pre-procedural information only. Panel B: sensitivity analysis in which the interventional collateral item is included in the PROGRESS-CTO score and added to the model; the item is not part of the proposed model.")
r <- IMG(r, "fig2_calibration.png", 6.0, 5.6)
r <- CAP(r, "Figure 2. Calibration in held-out clusters. Smoothed observed proportion with 95% confidence band; ticks show procedures with (top) and without (bottom) technical failure.")
r <- IMG(r, "fig4_decision_curve.png", 6.3, 3.8)
r <- CAP(r, "Figure 3. Decision curves in held-out clusters for classifying a procedure as high risk before it starts.")
r <- IMG(r, "fig5_nomogram.png", 6.3, 5.5)
r <- CAP(r, "Figure 4. Nomogram of the penalised model. Absolute risks require local recalibration before use in a new centre.")
r <- IMG(r, "figS1_length_effect.png", 6.3, 2.8)
r <- CAP(r, "Supplementary Figure S1. Associations of CTO length (reference 15 mm) and vessel diameter (reference 3.0 mm) with technical failure.")
r <- IMG(r, "figS2_center_OE.png", 6.3, 3.1)
r <- CAP(r, "Supplementary Figure S2. Observed to expected failures by centre in leave-one-centre-out validation.")
r <- IMG(r, "figS3_channel_recording.png", 6.3, 3.6)
r <- CAP(r, "Supplementary Figure S3. Recorded prevalence of corkscrew channel morphology by procedural pathway.")
print(r, target = file.path(OUT, "docs", "Results.docx"))
cat("docx done\n")
