################################################################################
# 08_anova.R  relative importance of predictors: plot(anova(fit)) (Harrell, rms)
# Wald chi-square minus d.f. per predictor, from the pooled penalised model
# (coefficients averaged over imputations, covariance from Rubin's rules)
################################################################################
source("/Users/apple/Desktop/sefa/Jan1/R/00_lib.R")
d <- readRDS(file.path(DER, "analysis.rds")); fin <- readRDS(file.path(DER, "final.rds"))
fl <- lapply(fin$sets, fit_lrm, y = d$y_fail, vars = X_MAIN, penalty = fin$fit$penalty)
Q  <- sapply(fl, coef); m <- ncol(Q)
V  <- Reduce(`+`, lapply(fl, vcov)) / m + (1 + 1 / m) * cov(t(Q))        # Rubin total covariance
x1 <- fin$sets[[1]]
nd <- data.frame(y = d$y_fail, Age = x1$age, Diameter = x1$diam, Length = x1$cto_len,
                 Ostial = x1$ostial, Calcification = x1$calc_sev, Stump = factor(x1$stump_ord, 0:2, c("Tapered", "Blunt", "None")),
                 Bend = x1$bend45, Opacification = x1$opac_poor, Tortuosity = x1$tort_ms, CABG = x1$prior_cabg, CC = x1$cc2, IC = x1$ic_abs)
label(nd$Age) <- "Age"; label(nd$Diameter) <- "Vessel diameter"; label(nd$Length) <- "CTO length"
label(nd$Ostial) <- "Ostial location"; label(nd$Calcification) <- "Severe calcification"; label(nd$Stump) <- "Proximal stump"
label(nd$Bend) <- "In-lesion bend >=45 degrees"; label(nd$Opacification) <- "Poor distal opacification"
label(nd$Tortuosity) <- "Proximal tortuosity"; label(nd$CABG) <- "Previous CABG"; label(nd$CC) <- "Collateral connection grade CC2"; label(nd$IC) <- "Unfavourable interventional collaterals"
nf <- lrm(y ~ Age + rcs(Diameter, KNOTS_D) + rcs(Length, KNOTS) + Ostial + Calcification + Stump + Bend + Opacification +
            Tortuosity + CABG + CC + IC, data = nd, penalty = fin$fit$penalty)
stopifnot(length(coef(nf)) == length(fin$fit$coef))                        # same column order as X_MAIN
nf$coefficients[] <- rowMeans(Q); nf$var[] <- V; nf$var.from.info.matrix <- NULL
an <- anova(nf); print(an)
a  <- as.data.frame(unclass(an)); a$term <- trimws(rownames(a)); a$chisq_minus_df <- a[["Chi-Square"]] - a[["d.f."]]
write.csv(a[, c("term", "Chi-Square", "d.f.", "P", "chisq_minus_df")], file.path(TAB, "anova.csv"), row.names = FALSE)
png(file.path(FIG, "FigureS4_importance.png"), 2100, 1500, res = 300)
plot(an, margin = c("chisq", "d.f.", "P"), rm.totals = TRUE, cex = .8); dev.off()
