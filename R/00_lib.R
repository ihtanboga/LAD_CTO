################################################################################
# 00_lib.R  shared functions (LAD-TOP score, analysis of 1 January 2027)
# Model: single-equation penalised (ridge) logistic regression, rms::lrm + pentrace
################################################################################
suppressPackageStartupMessages({
  library(mice); library(rms); library(Hmisc); library(parallel)
})

ROOT  <- "/Users/apple/Desktop/sefa"
OUT   <- file.path(ROOT, "Jan1")
DER   <- file.path(ROOT, "data_derived", "jan1")   # patient-level, not in the repository
TAB   <- file.path(OUT, "tables")
FIG   <- file.path(OUT, "figures")
CORES <- max(1, min(10, detectCores() - 1))

KNOTS   <- c(12, 25, 40)                            # CTO length, outcome-blind p10/p50/p90
KNOTS_D <- c(2.5, 3.0, 3.5)                         # vessel diameter, outcome-blind p10/p50/p90
X_MAIN <- c("age", "diam", "diam_s2", "cto_len", "len_s2", "ostial", "calc_sev", "stump_blunt",
            "stump_none", "bend45", "opac_poor", "tort_ms", "prior_cabg", "cc2", "ic_abs")
X_NOCC <- setdiff(X_MAIN, "cc2")                    # without collateral connection grade
X_NOIC <- setdiff(X_MAIN, "ic_abs")                 # sensitivity: without the interventional collateral item
X_PREV <- c("age", "diam", "cto_len", "len_s2", "ostial", "calc_sev", "stump_blunt", "stump_none",
            "bend45", "opac_poor", "tort_ms", "prior_cabg", "cc_ord", "ic_abs")   # linear diameter, CC grade per grade
X_EXT  <- c(X_NOIC, "rev_bend", "cont_bend", "cork") # supplementary: channel morphology in place of the item
X_S1   <- X_MAIN                                    # staged model, stage 1
X_S2   <- c("age", "cto_len", "ostial", "calc_sev", "opac_poor", "cc2", "ic_abs")  # stage 2
PEN_GRID <- c(0, .25, .5, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64)

IMP_BASE <- c("y_fail", "op_year", "age", "sex_male", "bmi", "creat", "diabetes", "htn",
              "prior_mi", "prior_cabg", "cabg_cto", "prior_pci", "prior_attempt", "n_vessel",
              "lvef_cat", "ostial", "in_stent", "bifurc", "cto_len", "diam", "calc_ord",
              "stump_ord", "bend45", "tort_ord", "opac_ord", "dvessel_ord", "cc_ord",
              "jcto_rec", "euro_rec", "ic_recorded")
IMP_EXT  <- c(IMP_BASE, "rev_bend", "cont_bend", "cork")
SCORES   <- c("JCTO", "CASTLE", "PROGRESS", "PROGRESS_noIC", "CL", "ORA", "RECHARGE")

## Derived predictors and competitor scores -----------------------------------
add_features <- function(x, ic) {
  x$len_s2      <- as.numeric(rcspline.eval(x$cto_len, knots = KNOTS, inclx = FALSE, norm = 2))
  x$diam_s2     <- as.numeric(rcspline.eval(x$diam, knots = KNOTS_D, inclx = FALSE, norm = 2))
  x$cc2         <- as.integer(x$cc_ord >= 2)        # CC2 vs CC0 or CC1
  x$ic_abs      <- 1L - ic                          # unfavourable interventional collaterals (CC score <2)
  x$calc_sev    <- as.integer(x$calc_ord == 3)
  x$stump_blunt <- as.integer(x$stump_ord == 1)
  x$stump_none  <- as.integer(x$stump_ord == 2)
  x$opac_poor   <- as.integer(x$opac_ord >= 1)
  x$tort_ms     <- as.integer(x$tort_ord >= 2)
  blunt_any <- as.integer(x$stump_ord >= 1)
  len20     <- as.integer(x$cto_len >= 20)
  x$JCTO          <- blunt_any + as.integer(x$calc_ord >= 1) + x$bend45 + len20 + x$prior_attempt
  x$CASTLE        <- x$prior_cabg + as.integer(x$age >= 70) + blunt_any +
                     as.integer(x$tort_ord == 3) + len20 + x$calc_sev
  x$PROGRESS_noIC <- x$stump_none + x$tort_ms
  x$PROGRESS      <- x$PROGRESS_noIC + (1L - ic)
  x$CL            <- 1.5 * x$prior_cabg + x$prior_mi + 2 * x$calc_sev + 1.5 * len20 + blunt_any
  x$ORA           <- x$ostial + 2L * as.integer(x$cc_ord == 0) + as.integer(x$age >= 75)
  x$RECHARGE      <- blunt_any + as.integer(x$calc_ord >= 2) + x$bend45 + len20 +
                     as.integer(x$dvessel_ord >= 1) + x$cabg_cto
  x
}

## Multiple imputation ---------------------------------------------------------
# test: logical; TRUE rows do not train the imputation model and their outcome is masked.
run_mice <- function(d, test = NULL, m = 20, maxit = 10, use_center = TRUE, seed = 1,
                     yvar = "y_fail", vars = IMP_BASE) {
  dat <- as.data.frame(d[, unique(c(vars, if (use_center) "center"))])
  dat$y_fail <- d[[yvar]]
  if (!is.null(test)) dat$y_fail[test] <- NA
  meth <- make.method(dat); meth[meth != ""] <- "pmm"
  if ("center" %in% names(dat)) meth["center"] <- ""
  mice(dat, m = m, maxit = maxit, method = meth, predictorMatrix = make.predictorMatrix(dat),
       ignore = if (is.null(test)) NULL else test, printFlag = FALSE, seed = seed)
}
imputed_sets <- function(imp, d, y) lapply(seq_len(imp$m), function(i) {
  x <- complete(imp, i); x$y_fail <- y; x$s1 <- d$s1
  add_features(x, d$ic_recorded)
})

## Penalised logistic regression (rms) ----------------------------------------
fit_lrm <- function(x, y, vars, penalty = 0) {
  dat <- data.frame(y = y, x[, vars, drop = FALSE])
  lrm(reformulate(vars, "y"), data = dat, x = TRUE, y = TRUE, penalty = penalty)
}
best_penalty <- function(x, y, vars) {
  f  <- fit_lrm(x, y, vars)
  tr <- function(grid) tryCatch(pentrace(f, grid, noaddzero = TRUE)$results.all, error = function(e) NULL)
  p  <- tr(PEN_GRID); fail <- 0
  if (is.null(p)) { fail <- 1; p <- tr(PEN_GRID[PEN_GRID > 0]) }   # retry without the unpenalised fit
  if (is.null(p)) return(c(penalty = NA, df = NA, fail = 2))       # recorded, never silently unpenalised
  i <- which.max(p$aic)
  c(penalty = p$penalty[i], df = p$df[i], fail = fail)
}
# One training set = list of imputed data frames. Penalty: median of the per-imputation
# optima (modified AIC); all imputations are then refitted with that single penalty and
# coefficients are averaged (Rubin's rules for the variance).
fit_pooled <- function(sets, y, vars) {
  bp   <- sapply(sets, best_penalty, y = y, vars = vars)
  if (all(is.na(bp["penalty", ]))) stop("penalty selection failed in every imputed data set")
  pen  <- median(bp["penalty", ], na.rm = TRUE)
  fits <- lapply(sets, fit_lrm, y = y, vars = vars, penalty = pen)
  Q <- sapply(fits, coef); m <- ncol(Q)
  U <- Reduce(`+`, lapply(fits, vcov)) / m
  B <- cov(t(Q))
  edf <- if (pen == 0) length(vars) else mean(sapply(sets, function(x) {
    p <- pentrace(fit_lrm(x, y, vars), pen, noaddzero = TRUE)$results.all
    p$df[p$penalty == pen][1]                    # effective d.f. at the chosen penalty
  }))
  list(coef = rowMeans(Q), se = sqrt(diag(U) + (1 + 1 / m) * diag(B)), penalty = pen,
       pen_by_imp = bp["penalty", ], pen_fail = sum(bp["fail", ] > 0), edf = edf, vars = vars)
}
lp_of <- function(b, x, vars) as.numeric(b[1] + as.matrix(x[, vars, drop = FALSE]) %*% b[-1])
lp_mean <- function(fit, sets) rowMeans(sapply(sets, function(x) lp_of(fit$coef, x, fit$vars)))

## Performance measures --------------------------------------------------------
fast_auc <- function(y, s) {
  r <- rank(s); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
logit_clip <- function(p) qlogis(pmin(pmax(p, 1e-5), 1 - 1e-5))
ici <- function(y, p) {
  fit <- suppressWarnings(loess(y ~ logit_clip(p), span = 0.75, degree = 2))
  mean(abs(predict(fit) - p), na.rm = TRUE)
}
perf <- function(y, lp) {
  p  <- plogis(lp)
  sl <- suppressWarnings(coef(glm(y ~ lp, family = binomial))[2])
  ci <- suppressWarnings(coef(glm(y ~ 1 + offset(lp), family = binomial))[1])
  br <- mean((y - p)^2)
  c(AUC = fast_auc(y, lp), slope = unname(sl), citl = unname(ci), OE = sum(y) / sum(p),
    ICI = ici(y, p), Brier = br,
    logloss = -mean(y * log(pmax(p, 1e-12)) + (1 - y) * log(pmax(1 - p, 1e-12))))
}
# AUC from within-stratum pairs only, weighted by the number of event/non-event pairs
strat_auc <- function(y, s, g) {
  g <- droplevels(factor(g))
  w <- tapply(y, g, function(v) sum(v == 1) * sum(v == 0))
  a <- sapply(levels(g), function(k) if (w[k] > 0) fast_auc(y[g == k], s[g == k]) else NA)
  sum(a * w, na.rm = TRUE) / sum(w[!is.na(a)])
}
net_benefit <- function(y, p, t) {
  pos <- p >= t
  sum(pos & y == 1) / length(y) - sum(pos & y == 0) / length(y) * t / (1 - t)
}

## One development/validation split -------------------------------------------
run_split <- function(d, test, label, m = 20, maxit = 10, seed = 1, yvar = "y_fail",
                      extended = FALSE) {
  set.seed(seed)
  y    <- d[[yvar]]
  imp  <- run_mice(d, test = test, m = m, maxit = maxit, use_center = FALSE, seed = seed,
                   yvar = yvar, vars = if (extended) IMP_EXT else IMP_BASE)
  sets <- imputed_sets(imp, d, y)
  tr <- lapply(sets, function(x) x[!test, ]); te <- lapply(sets, function(x) x[test, ])
  y_tr <- y[!test]
  res <- data.frame(id = d$id[test], split = label, y = y[test], cluster = d$cluster3[test],
                    center = d$center[test], complete = d$complete_main[test])
  fits <- list()
  if (extended) {
    fits$Extended <- fit_pooled(tr, y_tr, X_EXT)
    res$Extended  <- lp_mean(fits$Extended, te)
  } else {
    fits$Main <- fit_pooled(tr, y_tr, X_MAIN); res$Main <- lp_mean(fits$Main, te)
    fits$NoCC <- fit_pooled(tr, y_tr, X_NOCC); res$NoCC <- lp_mean(fits$NoCC, te)
    fits$NoIC <- fit_pooled(tr, y_tr, X_NOIC); res$NoIC <- lp_mean(fits$NoIC, te)
    fits$Prev <- fit_pooled(tr, y_tr, X_PREV); res$Prev <- lp_mean(fits$Prev, te)
    # staged: P(fail) = P(S1) * P(fail | S1); S1 = retrograde used or failure
    s1_tr <- d$s1[!test]
    fits$S1 <- fit_pooled(tr, s1_tr, X_S1)
    tr2 <- lapply(tr, function(x) x[s1_tr == 1, ])
    fits$S2 <- fit_pooled(tr2, y_tr[s1_tr == 1], X_S2)
    # product formed within each imputed data set, then averaged
    pm <- sapply(te, function(x) plogis(lp_of(fits$S1$coef, x, X_S1)) * plogis(lp_of(fits$S2$coef, x, X_S2)))
    res$Staged <- logit_clip(rowMeans(pm))
    for (s in SCORES) {
      res[[paste0(s, "_raw")]] <- rowMeans(sapply(te, `[[`, s))
      res[[paste0(s, "_lp")]]  <- rowMeans(mapply(function(a, b) {
        g <- suppressWarnings(glm(y_tr ~ s, family = binomial, data = data.frame(s = a[[s]])))
        as.numeric(predict(g, newdata = data.frame(s = b[[s]])))
      }, tr, te))
    }
  }
  list(pred = res, fits = fits)
}
splits_iecv3 <- function(d) lapply(levels(d$cluster3), function(k) list(test = d$cluster3 == k, label = k))
splits_loco6 <- function(d) lapply(levels(d$center),   function(k) list(test = d$center == k,   label = k))
run_splits <- function(d, sp, ...) {
  r <- mclapply(seq_along(sp), function(i) run_split(d, sp[[i]]$test, sp[[i]]$label, seed = 100 + i, ...),
                mc.cores = min(CORES, length(sp)))
  bad <- sapply(r, inherits, "try-error"); if (any(bad)) stop(r[[which(bad)[1]]])
  list(pred = do.call(rbind, lapply(r, `[[`, "pred")), fits = setNames(lapply(r, `[[`, "fits"),
                                                                     sapply(sp, `[[`, "label")))
}
