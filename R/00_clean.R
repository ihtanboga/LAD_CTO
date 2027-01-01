################################################################################
# 00_clean.R  reads the source data and derives the variables
# Input : df.xlsx (Sheet0)
# Output: data_derived/jan1/clean.rds
# No predictor-outcome association is computed here.
################################################################################
suppressPackageStartupMessages({library(readxl); library(dplyr); library(tidyr); library(readr)})

ROOT <- "/Users/apple/Desktop/sefa"
NA_TOKENS <- c("", "NA", "Missing Data", "unknown", "Not applicable", "Not Applicable")

raw <- read_excel(file.path(ROOT, "df.xlsx"), sheet = "Sheet0", col_types = "text",
                  na = NA_TOKENS, .name_repair = "minimal")
names(raw) <- trimws(gsub("<br/>", " ", names(raw)))
names(raw) <- make.unique(names(raw), sep = ".dup")
stopifnot(nrow(raw) == 1466, ncol(raw) == 143)

num <- function(x) suppressWarnings(as.numeric(x))

# Dates arrive either as Excel serial numbers or as ISO text.
parse_date <- function(x) {
  serial <- num(x)
  out <- as.Date(rep(NA_character_, length(x)))
  is_ser <- !is.na(serial)
  out[is_ser] <- as.Date(serial[is_ser], origin = "1899-12-30")
  iso <- substr(x[!is_ser], 1, 10)
  out[!is_ser] <- suppressWarnings(as.Date(iso))
  yr <- as.integer(format(out, "%Y"))
  out[!is.na(yr) & (yr < 1900 | yr > 2026)] <- NA
  out
}

# Anonymous centre labels, ordered by volume
CEN <- match(raw$center, names(sort(table(raw$center), decreasing = TRUE)))
stopifnot(!anyNA(CEN), max(CEN) == 6)

op_date <- parse_date(raw$`Operation date`)
birth   <- parse_date(raw$`Birth date`)
age     <- as.numeric(op_date - birth) / 365.25
age[!is.na(age) & (age < 18 | age > 100)] <- NA

d <- tibble(
  id        = as.integer(raw$Valid),
  center    = factor(paste0("Center-", CEN), levels = paste0("Center-", 1:6)),
  cluster3  = factor(ifelse(CEN <= 2, paste0("Center-", CEN), "Pool"), levels = c("Center-1", "Center-2", "Pool")),
  op_date   = op_date,
  op_year   = as.integer(format(op_date, "%Y")),

  # Outcome as recorded; investment procedures are excluded later in 01_data.R
  y_fail    = as.integer(raw$`Operation success` == "Not successful"),
  wire_cross_fail = case_when(raw$`Wire crossed correctly` == "0" ~ 1L,
                              raw$`Wire crossed correctly` == "1" ~ 0L,
                              TRUE ~ NA_integer_),

  # Clinical
  age       = age,
  sex_male  = case_when(raw$Sex == "Male" ~ 1L, raw$Sex == "Female" ~ 0L, TRUE ~ NA_integer_),
  bmi       = num(raw$`BMI (kg/m2)`),
  creat     = num(raw$`Baseline creatinine`),
  diabetes  = as.integer(num(raw$Diabetes)),
  htn       = as.integer(num(raw$Hypertension)),
  dyslip    = as.integer(num(raw$Dyslipidemia)),
  copd      = as.integer(num(raw$COPD)),
  prior_mi  = as.integer(raw$`Previous MI` != "0"),
  prior_cabg = as.integer(num(raw$`Previous CABG`)),
  cabg_cto  = as.integer(num(raw$`CABG territory of CTO`)),
  prior_pci = as.integer(num(raw$`Previous PCI`)),
  n_vessel  = as.integer(num(raw$`Numbere  of vessel disease (including CTO)`)),
  lvef_cat  = case_when(raw$`LV global EF` == ">=50%" ~ 2L,
                        raw$`LV global EF` == ">=35%<50%" ~ 1L,
                        raw$`LV global EF` == "<35%" ~ 0L, TRUE ~ NA_integer_),

  # Angiographic
  ostial    = as.integer(raw$`CTO location` == "ostial"),
  in_stent  = as.integer(num(raw$`In stent CTO`)),
  bifurc    = as.integer(num(raw$`Bifurcation involvement`)),
  prior_attempt = as.integer(num(raw$`Previous attempts No`) >= 1),
  cto_len   = num(raw$`CTO length (mm)`),
  diam      = num(raw$`Visual estimation vessel diameter (mm)`),
  calc_ord  = case_when(raw$Calcification == "None" ~ 0L,
                        raw$Calcification == "Mild (spots)" ~ 1L,
                        raw$Calcification == "Moderate (<=50% RLD)" ~ 2L,
                        raw$Calcification == "Severe (>50% RLD)" ~ 3L, TRUE ~ NA_integer_),
  stump_ord = case_when(raw$Stump == "Tapered stump" ~ 0L, raw$Stump == "Blunt stump" ~ 1L,
                        raw$Stump == "No stump" ~ 2L, TRUE ~ NA_integer_),
  bend45    = case_when(raw$`In CTO bend` == "<45" ~ 0L, raw$`In CTO bend` == ">=45" ~ 1L,
                        TRUE ~ NA_integer_),
  # "Not applicable" is treated as missing (NA_TOKENS)
  tort_ord  = case_when(grepl("^Straigh", raw$`Proximal tortuosity`) ~ 0L,
                        grepl("^Slight", raw$`Proximal tortuosity`) ~ 1L,
                        grepl("^Moderate", raw$`Proximal tortuosity`) ~ 2L,
                        grepl("^Severe", raw$`Proximal tortuosity`) ~ 3L, TRUE ~ NA_integer_),
  opac_ord  = case_when(raw$`Distal opacification` == "Good (as proximal)" ~ 0L,
                        raw$`Distal opacification` == "Faint (less than proximal)" ~ 1L,
                        raw$`Distal opacification` == "Not visible" ~ 2L, TRUE ~ NA_integer_),
  dvessel_ord = case_when(trimws(raw$`Distal Vessel`) == "minimal desease" ~ 0L,
                          trimws(raw$`Distal Vessel`) == "severe desease" ~ 1L,
                          trimws(raw$`Distal Vessel`) == "severe desease+caliber < 2mm" ~ 2L,
                          TRUE ~ NA_integer_),
  cc_ord    = case_when(raw$`Collateral circulation` == "CC0" ~ 0L,
                        raw$`Collateral circulation` == "CC1" ~ 1L,
                        raw$`Collateral circulation` == "CC2" ~ 2L,
                        raw$`Collateral circulation` == "CC3" ~ 3L,   # not a Werner grade; coded CC2 in 01_data.R
                        TRUE ~ NA_integer_),
  rev_bend  = as.integer(num(raw[[grep("^Reverse Bend", names(raw))[1]]])),
  cont_bend = as.integer(num(raw[[grep("^Continuous bends", names(raw))[1]]])),
  cork      = as.integer(num(raw[[grep("^Cork", names(raw))[1]]])),

  # Interventional collaterals from the CC score: 1 = favourable (score >=2), 0 = unfavourable
  ic_recorded = as.integer(num(raw$`İnterventional Collaterals`)),

  # Recorded scores (auxiliary variables for imputation)
  jcto_rec  = num(raw$`JCTO Score`),
  euro_rec  = num(raw$`Euro CTO Score`)
)

# Basic checks
stopifnot(sum(d$y_fail) == 148, sum(d$ostial) == 187, sum(d$ic_recorded == 0) == 543,
          sum(is.na(d$stump_ord)) == 195, sum(is.na(d$bend45)) == 178,
          sum(is.na(d$calc_ord)) == 107, sum(is.na(d$cto_len)) == 83)

# Spline knots: from the distribution, without reference to the outcome (p10, p50, p90)
len_q <- quantile(d$cto_len, c(.05, .10, .25, .50, .75, .90, .95), na.rm = TRUE)
cat("CTO length percentiles:\n"); print(len_q)
cat("Age:", round(quantile(d$age, c(.05, .5, .95), na.rm = TRUE), 1), "\n")
cat("Diameter:", quantile(d$diam, c(.05, .5, .95), na.rm = TRUE), "\n")

dir.create(file.path(ROOT, "data_derived", "jan1"), showWarnings = FALSE, recursive = TRUE)
saveRDS(d, file.path(ROOT, "data_derived", "jan1", "clean.rds"))
cat("Saved:", nrow(d), "procedures,", ncol(d), "variables\n")
