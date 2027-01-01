################################################################################
# 07_report.R  tables (CSV) and figures (PNG) from the saved analysis objects
################################################################################
source("/Users/apple/Desktop/sefa/Jan1/R/00_lib.R")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
SEED <- 20261115; set.seed(SEED)
d    <- readRDS(file.path(DER, "analysis.rds")); fin <- readRDS(file.path(DER, "final.rds"))
iecv <- readRDS(file.path(DER, "val_iecv3.rds"))$pred
loco <- readRDS(file.path(DER, "val_loco6.rds"))$pred
temp <- readRDS(file.path(DER, "val_temporal.rds"))$pred
ext  <- readRDS(file.path(DER, "val_extended.rds"))
sens <- readRDS(file.path(DER, "sensitivity.rds"))
iecv$Extended <- ext$pred$Extended[match(iecv$id, ext$pred$id)]; stopifnot(!anyNA(iecv$Extended))
NB   <- 2000
wcsv <- function(x, f) write.csv(x, file.path(TAB, f), row.names = FALSE)
COL  <- c(blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a", ink = "#0b0b0b", muted = "#52514e")
theme_set(theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "#e7e6e2", linewidth = .3),
          axis.title = element_text(colour = COL["muted"]), plot.title = element_text(face = "bold", size = 11),
          legend.position = "bottom", legend.title = element_blank()))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
}
fmt_ci <- function(x) c(est = x[1], lo = x[2], hi = x[3])

## Bootstrap helpers (rows resampled within stratum) ---------------------------
psapply <- function(x, f) { r <- mclapply(x, f, mc.cores = CORES); stopifnot(!any(sapply(r, inherits, "try-error"))); simplify2array(r) }
boot_idx <- function(g) { set.seed(SEED); replicate(NB, unlist(lapply(split(seq_along(g), g), function(r) sample(r, replace = TRUE))), simplify = FALSE) }
ci_stat <- function(stat, idx) {
  v <- psapply(idx, stat); est <- stat(seq_along(idx[[1]]))
  if (is.null(dim(v))) c(est, quantile(v, c(.025, .975), na.rm = TRUE))
  else cbind(est = est, lo = apply(v, 1, quantile, .025, na.rm = TRUE), hi = apply(v, 1, quantile, .975, na.rm = TRUE))
}
boot_p <- function(v) max(2 * min(mean(v <= 0), mean(v >= 0)), 1 / length(v))
perf_row <- function(pr, col, label, strat = NULL) {
  g   <- if (is.null(strat)) rep(1, nrow(pr)) else pr[[strat]]
  idx <- boot_idx(g)
  st  <- function(i) { p <- perf(pr$y[i], pr[[col]][i]); if (!is.null(strat)) p["AUC"] <- strat_auc(pr$y[i], pr[[col]][i], g[i]); p }
  r   <- ci_stat(st, idx)
  data.frame(validation = label, n = nrow(pr), events = sum(pr$y),
             AUC = r["AUC", 1], AUC_lo = r["AUC", 2], AUC_hi = r["AUC", 3],
             slope = r["slope", 1], slope_lo = r["slope", 2], slope_hi = r["slope", 3],
             citl = r["citl", 1], citl_lo = r["citl", 2], citl_hi = r["citl", 3],
             OE = r["OE", 1], OE_lo = r["OE", 2], OE_hi = r["OE", 3],
             ICI = r["ICI", 1], Brier = r["Brier", 1], logloss = r["logloss", 1])
}

## Table: baseline characteristics --------------------------------------------
desc <- function(v, label, type) {
  g <- list(All = rep(TRUE, nrow(d)), Success = d$y_fail == 0, Failure = d$y_fail == 1)
  f <- function(x) if (type == "cont") sprintf("%.1f (%.1f to %.1f)", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
                   else sprintf("%d (%.1f%%)", sum(x, na.rm = TRUE), 100 * mean(x, na.rm = TRUE))
  data.frame(characteristic = label, all = f(v[g$All]), success = f(v[g$Success]), failure = f(v[g$Failure]),
             missing = sum(is.na(v)))
}
t1 <- rbind(
  desc(d$age, "Age, years", "cont"), desc(d$sex_male, "Male sex", "bin"),
  desc(d$diabetes, "Diabetes", "bin"), desc(d$prior_mi, "Previous myocardial infarction", "bin"),
  desc(d$prior_cabg, "Previous CABG", "bin"), desc(d$prior_attempt, "Previous failed attempt", "bin"),
  desc(d$diam, "Vessel diameter, mm", "cont"), desc(d$cto_len, "CTO length, mm", "cont"),
  desc(d$ostial, "Ostial location", "bin"), desc(as.integer(d$calc_ord == 3), "Severe calcification", "bin"),
  desc(as.integer(d$stump_ord == 0), "Tapered stump", "bin"), desc(as.integer(d$stump_ord == 1), "Blunt stump", "bin"),
  desc(as.integer(d$stump_ord == 2), "No stump", "bin"), desc(d$bend45, "In-lesion bend >=45 degrees", "bin"),
  desc(as.integer(d$opac_ord >= 1), "Poor distal opacification", "bin"),
  desc(as.integer(d$tort_ord >= 2), "Moderate or severe proximal tortuosity", "bin"),
  desc(as.integer(d$cc_ord == 0), "Collateral connection grade CC0", "bin"),
  desc(as.integer(d$cc_ord == 1), "Collateral connection grade CC1", "bin"),
  desc(as.integer(d$cc_ord == 2), "Collateral connection grade CC2", "bin"),
  desc(1L - d$ic_recorded, "Unfavourable interventional collaterals (CC score <2)", "bin"),
  desc(d$retro, "Retrograde approach used", "bin"))
names(t1)[2:4] <- sprintf(c("All (n=%d)", "Success (n=%d)", "Failure (n=%d)"), c(nrow(d), sum(d$y_fail == 0), sum(d$y_fail == 1)))
wcsv(t1, "table1_baseline.csv")

## Table: performance of the main model ---------------------------------------
small <- paste0("Center-", 3:6)
perf_all <- function(col) rbind(
  do.call(rbind, lapply(levels(iecv$cluster), function(k) perf_row(iecv[iecv$cluster == k, ], col,
          paste0("Internal-external: ", ifelse(k == "Pool", "four smaller centres", k), " held out")))),
  perf_row(iecv, col, "Internal-external: all held-out clusters (within-centre AUC)", "center"),
  perf_row(loco, col, "Leave-one-centre-out: all centres (within-centre AUC)", "center"),
  perf_row(temp, col, "Temporal: procedures after 2022"))
perf_tab <- perf_all("Main"); wcsv(perf_tab, "performance.csv")
wcsv(perf_all("NoIC"), "performance_noic.csv")          # sensitivity: without the item

## Table: per-centre calibration, leave-one-centre-out ------------------------
cen <- do.call(rbind, lapply(levels(loco$center), function(k) {
  r <- perf_row(loco[loco$center == k, ], "Main", k); r$center <- k
  r[, c("center", "n", "events", "OE", "OE_lo", "OE_hi", "citl", "citl_lo", "citl_hi", "AUC", "AUC_lo", "AUC_hi")]
}))
ps <- perf_row(loco[loco$center %in% small, ], "Main", "Four smaller centres", "center"); ps$center <- "Four smaller centres (within-centre AUC)"
cen <- rbind(cen, ps[, names(cen)])
wcsv(cen, "center_calibration_loco.csv")

## Table: alternative models (same held-out procedures) -----------------------
e3 <- iecv
alt <- function(pr, col, label) {
  idx <- boot_idx(pr$center)
  st  <- function(i) c(AUC = strat_auc(pr$y[i], pr[[col]][i], pr$center[i]), perf(pr$y[i], pr[[col]][i])[c("logloss", "slope", "OE")],
                       dAUC = strat_auc(pr$y[i], pr[[col]][i], pr$center[i]) - strat_auc(pr$y[i], pr$Main[i], pr$center[i]),
                       dLL = unname(perf(pr$y[i], pr[[col]][i])["logloss"] - perf(pr$y[i], pr$Main[i])["logloss"]))
  r <- ci_stat(st, idx)
  data.frame(model = label, AUC = r["AUC", 1], AUC_lo = r["AUC", 2], AUC_hi = r["AUC", 3], logloss = r["logloss", 1],
             slope = r["slope", 1], OE = r["OE", 1], dAUC = r["dAUC", 1], dAUC_lo = r["dAUC", 2], dAUC_hi = r["dAUC", 3],
             dLL = r["dLL", 1], dLL_lo = r["dLL", 2], dLL_hi = r["dLL", 3])
}
alt_tab <- rbind(alt(e3, "Main", sprintf("Main model (%d parameters)", length(X_MAIN))),
                 alt(e3, "NoCC", sprintf("Without collateral connection grade (%d parameters)", length(X_NOCC))),
                 alt(e3, "Prev", "Linear diameter and CC grade per grade"),
                 alt(e3, "Staged", "Staged model"),
                 alt(e3, "NoIC", sprintf("Sensitivity: without interventional collateral item (%d parameters)", length(X_NOIC))),
                 alt(e3, "Extended", "Supplementary: channel morphology in place of the interventional collateral item"))
wcsv(alt_tab, "alternative_models.csv")

## Table: comparison with existing scores -------------------------------------
sc_lab <- c(JCTO = "J-CTO", CASTLE = "CASTLE (EuroCTO)", PROGRESS = "PROGRESS-CTO",
            PROGRESS_noIC = "PROGRESS-CTO (without interventional collateral item)", CL = "CL score", ORA = "Modified ORA", RECHARGE = "RECHARGE")
TH <- c(.10, .15, .20)
idx3 <- boot_idx(iecv$center)
cmp <- do.call(rbind, lapply(SCORES, function(s) {
  raw <- iecv[[paste0(s, "_raw")]]; slp <- iecv[[paste0(s, "_lp")]]
  st <- function(i) {
    y <- iecv$y[i]; g <- iecv$center[i]
    c(AUC = strat_auc(y, raw[i], g), dAUC = strat_auc(y, iecv$Main[i], g) - strat_auc(y, raw[i], g),
      dLL = unname(perf(y, iecv$Main[i])["logloss"] - perf(y, slp[i])["logloss"]),
      sapply(TH, function(t) net_benefit(y, plogis(iecv$Main[i]), t) - net_benefit(y, plogis(slp[i]), t)))
  }
  v <- psapply(idx3, st); e <- st(seq_len(nrow(iecv)))
  q <- function(k) quantile(v[k, ], c(.025, .975))
  data.frame(score = sc_lab[s], key = s, AUC = e[1], AUC_lo = q(1)[1], AUC_hi = q(1)[2],
             dAUC = e[2], dAUC_lo = q(2)[1], dAUC_hi = q(2)[2], p_dAUC = boot_p(v[2, ]),
             dLL = e[3], dLL_lo = q(3)[1], dLL_hi = q(3)[2],
             dNB10 = e[4], dNB10_lo = q(4)[1], dNB10_hi = q(4)[2], dNB15 = e[5], dNB15_lo = q(5)[1], dNB15_hi = q(5)[2],
             dNB20 = e[6], dNB20_lo = q(6)[1], dNB20_hi = q(6)[2])
}))
cmp$p_holm <- NA; pri <- cmp$key %in% c("JCTO", "CASTLE"); cmp$p_holm[pri] <- p.adjust(cmp$p_dAUC[pri], "holm")
wcsv(cmp, "score_comparison.csv")

## Table: sensitivity analysis without the interventional collateral item -----
ic_st <- function(i) {
  y <- iecv$y[i]; g <- iecv$center[i]; a <- function(v) strat_auc(y, v[i], g)
  ll <- function(v) unname(perf(y, v[i])["logloss"]); nb <- function(v) net_benefit(y, plogis(v[i]), .15)
  mi <- a(iecv$Main); m <- a(iecv$NoIC); pn <- a(iecv$PROGRESS_noIC_raw); pi <- a(iecv$PROGRESS_raw)
  j <- a(iecv$JCTO_raw); k <- a(iecv$CASTLE_raw)
  c(mi, m, pi, pn, mi - m, pi - pn, mi - pi, m - pn, m - j, m - k,
    ll(iecv$NoIC) - ll(iecv$JCTO_lp), ll(iecv$NoIC) - ll(iecv$CASTLE_lp), nb(iecv$NoIC) - nb(iecv$JCTO_lp), nb(iecv$NoIC) - nb(iecv$CASTLE_lp))
}
v <- psapply(idx3, ic_st); e <- ic_st(seq_len(nrow(iecv)))
ic_tab <- data.frame(
  quantity = c("AUC: LAD-TOP score", "AUC: LAD-TOP model without the item", "AUC: PROGRESS-CTO with the item", "AUC: PROGRESS-CTO without the item",
               "Gain from the item: LAD-TOP", "Gain from the item: PROGRESS-CTO", "LAD-TOP minus PROGRESS-CTO, both with the item",
               "LAD-TOP minus PROGRESS-CTO, both without the item", "LAD-TOP without the item minus J-CTO", "LAD-TOP without the item minus CASTLE",
               "Log loss: without the item minus J-CTO", "Log loss: without the item minus CASTLE",
               "Net benefit at 15%: without the item minus J-CTO", "Net benefit at 15%: without the item minus CASTLE"),
  key = c("main", "noic", "pi", "pn", "gain_m", "gain_p", "d_with", "d_without", "noic_jcto", "noic_castle",
          "ll_jcto", "ll_castle", "nb_jcto", "nb_castle"),
  est = e, lo = apply(v, 1, quantile, .025), hi = apply(v, 1, quantile, .975), p = NA)
ic_tab$p[5:10] <- apply(v[5:10, ], 1, boot_p)
wcsv(ic_tab, "ic_sensitivity.csv")

## Table: failures of penalty selection (retried, never silently unpenalised) --
pf_count <- function(obj) sum(unlist(lapply(obj$fits, function(f) sapply(f, `[[`, "pen_fail"))))
wcsv(data.frame(analysis = c("Internal-external", "Leave-one-centre-out", "Temporal", "Channel-field model",
                             names(sens)),
                penalty_failures = c(pf_count(readRDS(file.path(DER, "val_iecv3.rds"))), pf_count(readRDS(file.path(DER, "val_loco6.rds"))),
                                     pf_count(readRDS(file.path(DER, "val_temporal.rds"))), pf_count(ext), sapply(sens, pf_count))),
     "penalty_failures.csv")

## Table: sensitivity analyses -------------------------------------------------
srow <- function(pr, label) { r <- perf_row(pr, "Main", label, "center"); r[, c("validation", "n", "events", "AUC", "AUC_lo", "AUC_hi", "slope", "OE", "logloss")] }
sens_tab <- rbind(srow(iecv, "Primary analysis"),
                  srow(sens$all1466$pred, "Fifteen excluded procedures restored"),
                  srow(sens$wire$pred, "Outcome: wire-crossing failure only"),
                  srow(sens$y2019$pred, "Procedures from 2019 onwards"),
                  srow(sens$first$pred, "First procedure per patient (proxy identifier)"),
                  srow(iecv[iecv$complete, ], "Held-out procedures with complete predictors"))
wcsv(sens_tab, "sensitivity.csv")

## Table: net benefit ----------------------------------------------------------
ths <- seq(.05, .35, .01)
dca <- do.call(rbind, lapply(ths, function(t) data.frame(threshold = t,
  model = c("LAD-TOP score", "J-CTO", "CASTLE", "Treat all as high risk"),
  nb = c(net_benefit(iecv$y, plogis(iecv$Main), t), net_benefit(iecv$y, plogis(iecv$JCTO_lp), t),
         net_benefit(iecv$y, plogis(iecv$CASTLE_lp), t), mean(iecv$y) - (1 - mean(iecv$y)) * t / (1 - t)))))
wcsv(dca, "net_benefit.csv")

## Table: predicted vs observed by risk group (held-out predictions) ----------
p <- plogis(iecv$Main); grp <- cut(p, c(0, .05, .10, .20, 1), labels = c("<5%", "5% to <10%", "10% to <20%", ">=20%"), right = FALSE)
wcsv(data.frame(risk_group = levels(grp), n = as.integer(table(grp)), failures = as.integer(tapply(iecv$y, grp, sum)),
                observed = as.numeric(tapply(iecv$y, grp, mean)), predicted = as.numeric(tapply(p, grp, mean))), "risk_groups.csv")

## Extended (channel field) model coefficients, supplementary -----------------
ef <- ext$fits[[1]]$Extended
wcsv(data.frame(note = "Coefficients from the training set with Center-1 held out", term = names(ef$coef), beta = ef$coef,
                OR = exp(ef$coef)), "extended_model_coefficients.csv")

################################ FIGURES ########################################
## Figure 2: calibration -------------------------------------------------------
cal <- rbind(transform(iecv, panel = "All held-out clusters"),
             transform(iecv, panel = ifelse(cluster == "Pool", "Four smaller centers held out", paste(cluster, "held out"))))
cal$panel <- factor(cal$panel, levels = c("All held-out clusters", "Center-1 held out", "Center-2 held out", "Four smaller centers held out"))
cal$p <- plogis(cal$Main)
f2 <- ggplot(cal, aes(p, y)) +
  geom_abline(slope = 1, intercept = 0, colour = COL["muted"], linetype = 2, linewidth = .4) +
  geom_smooth(method = "loess", span = .9, se = TRUE, colour = COL["blue"], fill = COL["blue"], alpha = .15, linewidth = .8) +
  geom_rug(data = subset(cal, y == 0), sides = "b", alpha = .15, colour = COL["muted"]) +
  geom_rug(data = subset(cal, y == 1), sides = "t", alpha = .35, colour = COL["orange"]) +
  facet_wrap(~panel, nrow = 2) + coord_cartesian(xlim = c(0, .6), ylim = c(0, .6)) +
  labs(x = "Predicted risk of technical failure", y = "Observed proportion")
save_fig(f2, "Figure3_calibration", 7, 6.5)

## Figure 3: discrimination vs existing scores --------------------------------
m  <- perf_tab[grepl("all held-out clusters", perf_tab$validation), ]
mi <- alt_tab[grepl("^Sensitivity", alt_tab$model), ]
dA <- rbind(data.frame(score = "LAD-TOP score", AUC = m$AUC, lo = m$AUC_lo, hi = m$AUC_hi, own = TRUE),
            data.frame(score = cmp$score, AUC = cmp$AUC, lo = cmp$AUC_lo, hi = cmp$AUC_hi, own = FALSE)[cmp$key != "PROGRESS_noIC", ])
dB <- rbind(data.frame(score = "LAD-TOP model without interventional collateral item", AUC = mi$AUC, lo = mi$AUC_lo, hi = mi$AUC_hi, own = TRUE),
            data.frame(score = cmp$score, AUC = cmp$AUC, lo = cmp$AUC_lo, hi = cmp$AUC_hi, own = FALSE)[cmp$key == "PROGRESS_noIC", ])
auc_panel <- function(x, title, xlab) {
  x$score <- factor(x$score, levels = x$score[order(x$AUC)])
  ggplot(x, aes(AUC, score, colour = own)) + geom_vline(xintercept = .5, colour = COL["muted"], linetype = 2, linewidth = .4) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = .7) + geom_point(size = 2.6) +
    geom_text(aes(x = hi, label = sprintf("%.2f", AUC)), hjust = -.35, size = 3.2, colour = COL["ink"]) +
    scale_colour_manual(values = c(`TRUE` = unname(COL["blue"]), `FALSE` = unname(COL["muted"])), guide = "none") +
    scale_x_continuous(limits = c(.45, .9), breaks = seq(.5, .9, .1)) + labs(x = xlab, y = NULL, title = title) +
    theme(plot.title.position = "plot")
}
f3 <- auc_panel(dA, "A. Primary analysis", NULL) /
      auc_panel(dB, "B. Sensitivity analysis: interventional collateral item excluded",
                "Within-center AUC in held-out clusters (95% CI)") + plot_layout(heights = c(nrow(dA), nrow(dB)))
save_fig(f3, "Figure2_discrimination", 7.4, 5)

## Figure 4: decision curve ----------------------------------------------------
dca$model <- factor(dca$model, levels = c("LAD-TOP score", "J-CTO", "CASTLE", "Treat all as high risk"))
f4 <- ggplot(dca, aes(threshold, nb, colour = model, linetype = model)) + geom_hline(yintercept = 0, colour = COL["muted"], linewidth = .4) +
  geom_line(linewidth = .8) +
  scale_colour_manual(values = unname(c(COL["blue"], COL["orange"], COL["aqua"], COL["muted"]))) +
  scale_linetype_manual(values = c(1, 1, 1, 2)) + coord_cartesian(ylim = c(-.02, .06)) +
  scale_x_continuous(labels = function(x) paste0(round(100 * x), "%")) +
  labs(x = "Threshold probability of technical failure", y = "Net benefit")
save_fig(f4, "Figure4_decision_curve", 7, 4.2)

## Figure 5: nomogram (pooled penalised coefficients) -------------------------
x1 <- fin$sets[[1]]
nd <- data.frame(y = d$y_fail, Age = x1$age, Diameter = x1$diam, Length = x1$cto_len,
                 CC = factor(x1$cc2, 0:1, c("CC0 or CC1", "CC2")),
                 Ostial = factor(x1$ostial, 0:1, c("No", "Yes")), Calcification = factor(x1$calc_sev, 0:1, c("Not severe", "Severe")),
                 Stump = factor(x1$stump_ord, 0:2, c("Tapered", "Blunt", "None")), Bend = factor(x1$bend45, 0:1, c("<45", ">=45")),
                 Opacification = factor(x1$opac_poor, 0:1, c("Good", "Poor")), Tortuosity = factor(x1$tort_ms, 0:1, c("None or mild", "Moderate or severe")),
                 CABG = factor(x1$prior_cabg, 0:1, c("No", "Yes")), IC = factor(x1$ic_abs, 0:1, c("Favourable", "Unfavourable")))
label(nd$Age) <- "Age (years)"; label(nd$Diameter) <- "Vessel diameter (mm)"; label(nd$Length) <- "CTO length (mm)"
label(nd$Ostial) <- "Ostial location"; label(nd$Calcification) <- "Calcification"; label(nd$Stump) <- "Proximal stump"
label(nd$Bend) <- "In-lesion bend (degrees)"; label(nd$Opacification) <- "Distal opacification"
label(nd$Tortuosity) <- "Proximal tortuosity"; label(nd$CABG) <- "Previous CABG"; label(nd$CC) <- "Collateral connection grade"; label(nd$IC) <- "Interventional collaterals"
dd <- datadist(nd); options(datadist = "dd")
nf <- lrm(y ~ Age + rcs(Diameter, KNOTS_D) + rcs(Length, KNOTS) + Ostial + Calcification + Stump + Bend + Opacification + Tortuosity + CABG + CC + IC,
          data = nd, penalty = fin$fit$penalty)
stopifnot(length(coef(nf)) == length(fin$fit$coef)); nf$coefficients[] <- fin$fit$coef   # same column order as X_MAIN
nom <- nomogram(nf, fun = plogis, funlabel = "Risk of technical failure", fun.at = c(.01, .02, .05, .1, .2, .3, .5, .7),
                Length = c(5, 10, 15, 20, 25, 30, 40, 50, 60), Age = seq(30, 90, 10), Diameter = seq(2, 4.5, .5), lp = FALSE)
png(file.path(FIG, "FigureS5_nomogram.png"), 2400, 2250, res = 300)
par(mar = c(1, 1, 1, 1)); plot(nom, xfrac = .38, cex.axis = .7, cex.var = .8, lmgp = .25); dev.off()

## Supplementary figure: CTO length and vessel diameter effects ---------------
fl <- lapply(fin$sets, fit_lrm, y = d$y_fail, vars = X_MAIN, penalty = fin$fit$penalty)
curve_or <- function(gx, ref, knots, tm) {
  L <- function(v) cbind(v, as.numeric(rcspline.eval(v, knots = knots, inclx = FALSE, norm = 2)))
  C <- L(gx) - L(rep(ref, length(gx)))
  Q <- sapply(fl, function(f) C %*% coef(f)[tm])
  U <- sapply(fl, function(f) diag(C %*% vcov(f)[tm, tm] %*% t(C)))
  se <- sqrt(rowMeans(U) + (1 + 1 / ncol(Q)) * apply(Q, 1, var))
  data.frame(x = gx, or = exp(rowMeans(Q)), lo = exp(rowMeans(Q) - 1.96 * se), hi = exp(rowMeans(Q) + 1.96 * se))
}
or_plot <- function(z, xlab, title) ggplot(z, aes(x, or)) + geom_hline(yintercept = 1, colour = COL["muted"], linetype = 2, linewidth = .4) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = COL["blue"], alpha = .15) + geom_line(colour = COL["blue"], linewidth = .8) +
  scale_y_log10() + labs(x = xlab, y = "Odds ratio for technical failure", title = title)
fs1 <- or_plot(curve_or(5:60, 15, KNOTS, c("cto_len", "len_s2")), "CTO length (mm)", "A. CTO length (reference 15 mm)") +
       or_plot(curve_or(seq(2, 4.5, .05), 3, KNOTS_D, c("diam", "diam_s2")), "Vessel diameter (mm)", "B. Vessel diameter (reference 3.0 mm)")
save_fig(fs1, "FigureS1_length_diameter", 9, 4)

## Supplementary figure: per-centre observed/expected ratio -------------------
cd <- cen[cen$center %in% levels(loco$center), ]
cd$lab <- sprintf("%s (n=%d, %d failures)", cd$center, cd$n, cd$events); cd$lab <- factor(cd$lab, levels = rev(cd$lab))
fs2 <- ggplot(cd, aes(OE, lab)) + geom_vline(xintercept = 1, colour = COL["muted"], linetype = 2, linewidth = .4) +
  geom_errorbarh(aes(xmin = OE_lo, xmax = OE_hi), height = 0, linewidth = .7, colour = COL["blue"]) +
  geom_point(size = 2.6, colour = COL["blue"]) + scale_x_log10(breaks = c(.25, .5, 1, 2, 4)) +
  labs(x = "Observed / expected failures when the centre is held out (95% CI, log scale)", y = NULL)
save_fig(fs2, "FigureS2_center_OE", 7, 3.4)

## Supplementary figure: recording of corkscrew channel by pathway ------------
asc <- read.csv(file.path(TAB, "channel_ascertainment.csv"))
asc$pct <- 100 * asc$cork_pos / asc$n; asc$pathway <- factor(asc$pathway, levels = asc$pathway)
fs3 <- ggplot(asc, aes(pathway, pct)) + geom_col(fill = COL["blue"], width = .55) +
  geom_text(aes(label = sprintf("%d/%d (%.1f%%)", cork_pos, n, pct)), vjust = -.5, size = 3.3, colour = COL["ink"]) +
  scale_y_continuous(limits = c(0, 100), labels = function(x) paste0(x, "%")) +
  labs(x = NULL, y = "Corkscrew channel recorded as present")
save_fig(fs3, "FigureS3_channel_recording", 7, 4)
cat("report done\n")
