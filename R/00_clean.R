################################################################################
# 01_clean.R — df.xlsx okunur, değişkenler türetilir, sözlük ve Tablo 1 hazırlanır.
# Girdi : df.xlsx (Sheet0)
# Çıktı : data_derived/analysis.rds, outputs/tables/{dictionary,missing_by_center,
#         flow}.csv
# Not   : Bu betik yordayıcı-sonlanım ilişkisi hesaplamaz.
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

# Excel tarihleri metin okununca seri numarası ya da ISO metni olarak gelir.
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

op_date <- parse_date(raw$`Operation date`)
birth   <- parse_date(raw$`Birth date`)
age     <- as.numeric(op_date - birth) / 365.25
age[!is.na(age) & (age < 18 | age > 100)] <- NA

d <- tibble(
  id        = as.integer(raw$Valid),
  center    = factor(raw$center, levels = c("C3", "E5", "F6", "B2", "A1", "D4")),
  cluster3  = factor(ifelse(raw$center %in% c("C3", "E5"), raw$center, "Pool"),
                     levels = c("C3", "E5", "Pool")),
  op_date   = op_date,
  op_year   = as.integer(format(op_date, "%Y")),

  # Sonlanım: olduğu gibi kabul edilir (investment vakaları dahil).
  y_fail    = as.integer(raw$`Operation success` == "Not successful"),
  wire_cross_fail = case_when(raw$`Wire crossed correctly` == "0" ~ 1L,
                              raw$`Wire crossed correctly` == "1" ~ 0L,
                              TRUE ~ NA_integer_),

  # Klinik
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

  # Anjiyografik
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
  # "Not applicable" NA_TOKENS ile NA oldu (kullanıcı kararı).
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
                        raw$`Collateral circulation` == "CC3" ~ 3L, TRUE ~ NA_integer_),
  rev_bend  = as.integer(num(raw[[grep("^Reverse Bend", names(raw))[1]]])),
  cont_bend = as.integer(num(raw[[grep("^Continuous bends", names(raw))[1]]])),
  cork      = as.integer(num(raw[[grep("^Cork", names(raw))[1]]])),

  # Yalnızca PROGRESS-CTO karşılaştırması için; modele ve imputasyona GİRMEZ.
  ic_recorded = as.integer(num(raw$`İnterventional Collaterals`)),

  # Kayıtlı skorlar (yalnızca yardımcı/duyarlılık)
  jcto_rec  = num(raw$`JCTO Score`),
  euro_rec  = num(raw$`Euro CTO Score`)
)

# Temel doğrulamalar (ön analizle uyum)
stopifnot(sum(d$y_fail) == 148, sum(d$ostial) == 187, sum(d$ic_recorded == 0) == 543,
          sum(is.na(d$stump_ord)) == 195, sum(is.na(d$bend45)) == 178,
          sum(is.na(d$calc_ord)) == 107, sum(is.na(d$cto_len)) == 83)

# Spline düğümleri: sonlanıma bakılmadan dağılımdan (p10, p50, p90).
len_q <- quantile(d$cto_len, c(.05, .10, .25, .50, .75, .90, .95), na.rm = TRUE)
cat("CTO uzunluğu yüzdelikleri:\n"); print(len_q)
cat("Yaş:", round(quantile(d$age, c(.05, .5, .95), na.rm = TRUE), 1), "\n")
cat("Çap:", quantile(d$diam, c(.05, .5, .95), na.rm = TRUE), "\n")

model_vars <- c("age", "diam", "cto_len", "ostial", "calc_ord", "stump_ord", "bend45",
                "opac_ord", "tort_ord", "prior_cabg", "cc_ord", "rev_bend", "cont_bend", "cork")

miss <- d %>% select(center, all_of(model_vars), dvessel_ord, n_vessel, creat,
                     jcto_rec, euro_rec) %>%
  group_by(center) %>% summarise(n = n(), across(everything(), ~ sum(is.na(.x))), .groups = "drop")
write_csv(miss, file.path(ROOT, "outputs/tables/missing_by_center.csv"))

cc <- complete.cases(d[model_vars])
flow <- tibble(
  step = c("Toplam kayıt", "Sonlanım başarısız", "Model değişkenlerinde tam kayıt",
           "Tam kayıtta olay", "En az bir model değişkeni eksik"),
  n = c(nrow(d), sum(d$y_fail), sum(cc), sum(d$y_fail[cc]), sum(!cc)))
write_csv(flow, file.path(ROOT, "outputs/tables/flow.csv")); print(flow)

dict <- tibble(
  variable = c("y_fail", "age", "diam", "cto_len", "ostial", "calc_ord", "stump_ord", "bend45",
               "opac_ord", "tort_ord", "prior_cabg", "cc_ord", "rev_bend", "cont_bend", "cork"),
  source = c("Operation success", "Operation date - Birth date",
             "Visual estimation vessel diameter (mm)", "CTO length (mm)", "CTO location",
             "Calcification", "Stump", "In CTO bend", "Distal opacification",
             "Proximal tortuosity", "Previous CABG", "Collateral circulation",
             "Reverse Bend in course of collateral", "Continuous bends within course of collateral",
             "Cork screw"),
  model_form = c("Sonlanım: 1 = Not successful", "Sürekli, doğrusal (yıl)", "Sürekli, doğrusal (mm)",
                 "Sürekli, 3 düğümlü rcs (mm)", "1 = ostial", "calc_sev: 3 vs 0-2",
                 "2 d.f.: tapered / blunt / no stump", "1 = >=45",
                 "opac_poor: faint veya not visible vs good",
                 "tort_ms: moderate/severe vs straight/slight", "1 = evet",
                 "Sıralı, doğrusal (CC0-3)", "1 = evet", "1 = evet", "1 = evet"))
write_csv(dict, file.path(ROOT, "outputs/tables/dictionary.csv"))

saveRDS(d, file.path(ROOT, "data_derived/analysis.rds"))
cat("Kaydedildi:", nrow(d), "hasta,", ncol(d), "değişken\n")
