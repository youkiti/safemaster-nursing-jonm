# =============================================================================
# derive_cohort.R — shared derivations for the nursing incident analysis
#
# Centralize cohort definitions, variable derivations, severity definitions, and figure
# helpers to prevent numerical drift. Define logical `prod` before sourcing:
# TRUE selects the r19 RDS; FALSE selects the synthetic 100-row data.
#
# Analysis definitions:
# - Cohort A: a nurse (code 2) in any of the ten staff occupation slots.
# - Main analysis: cohort A excluding unknown accident severity (code 6).
# - Primary severe outcome: accident severity 1 (death), OR severity 2/3 with
#   treatment intensity 3. Secondary outcome: accident severity in {1,2}.
# - Main age groups: pediatric codes 1-2, adult 3-7, older adult 8-11 (70+).
#   Sensitivity analysis uses older adult codes 7-11 (60+).
# - Disease names are free text; use 14 pre-incident patient-state flags instead.
# - Four contributing-factor groups: staff behavior, human factors, environment/
#   equipment, and other.
# - Shift codes: 8=two, 9=three, 10=four, 11=no shifts, 12=unknown;
#   0-7 are uninterpretable contamination by on-call frequency codes.
# - Night/on-call frequency 8 is unknown (NA); weekly hours above 168 become NA.
# - Figure 1 uses incident types with n>=50 (55 levels).
#
# Additional regression and sensitivity variables:
# - Individual patient-state flags become vuln_<English slug> Yes/No factors in d2;
#   the aggregate vulnerable_f is retained.
# - Experience and tenure use years*12 + months. exp_yr retains its name but
#   includes the fractional year from months.
# - Occurrence scene: 19 levels with n>=50, pooled scenes, and Unknown.
#   Time: 12 two-hour bins or three shifts plus Unknown; weekday class: daytype.
# - Fixed cutpoints, rather than quantiles, keep covariate groups comparable across
#   subsets. Explicit Unknown categories retain missing observations.
# - Severity bounds: tx_missing, sev_ambiguous, severe_lower (=severe), severe_upper.
# - Cohort flags: cohort_wide, nurse_slot1, single_staff_nurse, n_nurses, wide_only;
#   these mark subsets without filtering rows here.
# - age_grp60: pediatric 1-2, adult 3-6 (20-59), older adult 7-11 (60+), and Unknown.
#   age_grp, age_grp2, and elderly60 retain their definitions.
# - Broad-cohort staff variables use pick_wide(): the lowest-numbered nurse,
#   associate nurse, or midwife. The 374 wide_only reports have no nurse, so
#   pick_nurse() would return NA for every staff variable. Apply the same fixed
#   cutpoints to exp_months_w/tenure_months_w/night_w/wkhours_w as in the main analysis.
# Validation checks compare these derivations with known production counts.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(gtsummary)
  library(gt)
})

# Resolve the root using .safemaster-root, independently of the working directory.
# -----------------------------------------------------------------------------
root <- normalizePath(".")
while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root)
  root <- dirname(root)
PROJ   <- file.path(root, "projects", "nursing_incidents")
OUTDIR <- file.path(PROJ, "output")
SYNTH_CSV <- Sys.getenv("SAFEMASTER_SYNTH_CSV",
                        file.path(root, "data", "架空データ100行_r19.csv"))
PREFIX <- if (prod) "prod" else "synth"

source(file.path(root, "shared", "safe_cols.R"))

num  <- function(x) suppressWarnings(as.numeric(x))
f_n  <- function(x) formatC(x, big.mark = ",", format = "d")
# Format counts and percentages. ifelse() returns the length of its test argument:
# a scalar denominator would truncate the result to length one and recycle the first
# percentage across rows. Recycle d to length(n) explicitly and assign by index.
pctf <- function(n, d) {
  d <- rep_len(d, length(n))
  out <- rep(NA_character_, length(n))
  zero <- !is.na(n) & !is.na(d) & d == 0
  out[zero] <- "0 (0.0)"
  ok <- !is.na(n) & !is.na(d) & d != 0
  out[ok] <- sprintf("%d (%.1f)", n[ok], 100 * n[ok] / d[ok])
  out
}
pct1 <- function(n, d) {
  d <- rep_len(d, length(n))
  out <- rep(NA_character_, length(n))
  zero <- !is.na(n) & !is.na(d) & d == 0
  out[zero] <- "0.0"
  ok <- !is.na(n) & !is.na(d) & d != 0
  out[ok] <- sprintf("%.1f", 100 * n[ok] / d[ok])
  out
}

# -----------------------------------------------------------------------------
# Read all columns as character: mixed "." values can silently become NA under type inference.
# -----------------------------------------------------------------------------
if (prod) {
  d <- readRDS(file.path(root, "data", "safemaster_r19_text.rds"))
} else {
  d <- read.csv(SYNTH_CSV,
                fileEncoding = "UTF-8-BOM", check.names = FALSE,
                colClasses = "character")
}
names(d) <- make.unique(names(d))
d[d == "." | d == ""] <- NA

# Verify business category: all r19 reports are code 1; near misses invalidate the severity definition.
if (prod) stopifnot(all(num(col_first(d, "事業区分")) == 1, na.rm = TRUE))

# -----------------------------------------------------------------------------
# Validate all referenced columns up front to prevent silent missing-column NAs.
# -----------------------------------------------------------------------------
assert_cols(d, c(
  "事業区分", "事例ID", "報告年", "事故の程度", "治療の程度", "概要", "種類",
  "患者の年齢", "患者の性別", "手術室", "病室",
  "ＩＣＵ", "ＣＣＵ", "ＮＩＣＵ", "外来処置室", "外来診察室", "外来待合室", "救急外来",
  paste0("当事者職種_", 1:10),
  paste0("当事者職種経験（年数）_", 1:10),
  paste0("当事者職種経験（月数）_", 1:10),
  paste0("当事者部署配属期間（年数）_", 1:10),
  paste0("当事者部署配属期間（月数）_", 1:10),
  paste0("直前１週間の当直・夜勤回数_", 1:10),
  paste0("直前１週間の勤務時間_", 1:10),
  paste0("勤務形態_", 1:10),
  "意識障害", "下肢障害", "構音障害", "視覚障害", "床上安静", "上肢障害", "睡眠中",
  "精神障害", "聴覚障害", "認知症・健忘", "歩行障害", "麻酔中・麻酔前後", "薬剤の影響下",
  "その他特記する心身状態あり",
  "発生要因_当事者の行動に関わる要因", "発生要因_ヒューマンファクター",
  "発生要因_環境・設備機器", "発生要因_その他",
  "発生場面", "発生時間帯", "曜日区分"
))

# -----------------------------------------------------------------------------
# English incident-type labels use the extracted classification CSV as the source.
# Avoid repeatedly reading the 373 MB master workbook classification sheet.
# The extract contains 137 incident types, 54 scenes, and 156 incident-content codes.
# -----------------------------------------------------------------------------
shurui_en <- c(
  "1"="CT", "2"="IABP", "3"="IVR (vascular catheter intervention)", "4"="MRI",
  "5"="Drain-related procedure", "6"="Treadmill test", "7"="Pulse oximeter",
  "8"="Pain clinic", "9"="Pacemaker", "10"="Portable X-ray", "11"="Rehabilitation",
  "12"="Transfer assistance", "13"="During transfer/movement", "14"="General radiography",
  "15"="Feeding tube (NG/ED)", "16"="Lower GI", "17"="Lower GI imaging",
  "18"="Thoracotomy", "19"="Open-heart surgery", "20"="Craniotomy", "21"="Laparotomy",
  "22"="Outing/overnight leave", "23"="Nuclear medicine test", "24"="Patient observation",
  "25"="Management of items around patient", "26"="Invasive dental treatment",
  "27"="Ophthalmologic exam", "28"="Tracheostomy cannula", "29"="Endotracheal tube",
  "30"="Bronchoscopy", "31"="Tracheostomy", "32"="Tracheal intubation",
  "33"="Tracheal/oral suctioning", "34"="Inhalation anesthesia", "35"="Chest tube/drain",
  "36"="Endoscopic surgery", "37"="Local anesthesia", "38"="Electromyography",
  "39"="Tube feeding", "40"="Oral intake", "41"="Vaginal delivery",
  "42"="Blood purification catheter", "43"="Blood purification catheter/circuit",
  "44"="Blood purification device", "45"="Blood purification therapy (incl. hemodialysis)",
  "46"="Blood product", "47"="Vascular catheter imaging (angiography)",
  "48"="Vascular access", "49"="Blood glucose testing (ward-based)",
  "50"="Specimen testing", "51"="Anticoagulant", "52"="Antineoplastic agent",
  "53"="Antidiabetic drug", "54"="Anxiolytic", "55"="Dressing assistance",
  "56"="Epidural catheter", "57"="Hyperbaric oxygen therapy device", "58"="Blood sampling",
  "59"="Urine sampling", "60"="Stool sampling", "61"="Sputum sampling",
  "62"="Three-way stopcock", "63"="During a walk", "64"="Oxygen therapy",
  "65"="Oxygen therapy device", "66"="Extremities", "67"="Dental exam",
  "68"="Dental prosthesis/filling", "69"="Dental rotary grinding instrument",
  "70"="Dental root canal instrument", "71"="ENT exam", "72"="While sleeping",
  "73"="Cardiovascular drug", "74"="Defibrillator", "75"="Upper GI",
  "76"="Upper GI imaging", "77"="Meal assistance", "78"="During meal",
  "79"="Cardiac massage", "80"="ECG/blood pressure monitor", "81"="ECG test",
  "82"="Ventilator", "83"="Cardiopulmonary bypass", "84"="Induced abortion",
  "85"="Hypnotic (sleep-inducing drug)", "86"="Bed bath (wiping)",
  "87"="Intravenous anesthesia", "88"="Spinal/epidural anesthesia", "89"="Puncture fluid",
  "90"="General anesthesia (inhalation + IV)", "91"="Wound care", "92"="Repositioning",
  "93"="Temperature management", "94"="While changing clothes",
  "95"="Central venous line", "96"="Ultrasound", "97"="Low-pressure continuous suction device",
  "98"="Cesarean section", "99"="Arterial line", "100"="Endoscope",
  "101"="Endoscopic treatment", "102"="Bathing assistance", "103"="While bathing",
  "104"="Urinary catheter", "105"="Ventricular/cisternal drain", "106"="EEG",
  "107"="Toileting assistance", "108"="While toileting", "109"="Pulmonary function test",
  "110"="Meal serving", "111"="Transport", "112"="Subcutaneous continuous suction drain",
  "113"="Non-invasive dental treatment", "114"="Pathology test",
  "115"="Abdominal (peritoneal) drain", "116"="Incubator", "117"="Radiation therapy",
  "118"="Anesthesia machine", "119"="Narcotic", "120"="Peripheral venous line",
  "121"="Infusion/injection pump", "122"="Compress therapy", "123"="Other",
  "124"="Other drain/tube", "125"="Other medical device", "126"="Other general procedure",
  "127"="Other imaging test", "128"="Other functional test", "129"="Other emergency procedure",
  "130"="Other specimen collection", "131"="Other treatment", "132"="Other surgery",
  "133"="Other physiological test", "134"="Other endoscopic test",
  "135"="Other delivery/abortion-related", "136"="Other anesthesia",
  "137"="Other care/ADL support"
)

gaiyo_en <- c("1"="Drain/tube", "2"="Medical devices", "3"="Examination",
              "4"="Treatment/procedure", "5"="Medication", "6"="Blood transfusion",
              "7"="Care/ADL support", "8"="Other")
gaiyo_lv <- c("Care/ADL support", "Other", "Drain/tube", "Medication",
              "Treatment/procedure", "Medical devices", "Examination", "Blood transfusion")

# -----------------------------------------------------------------------------
# Scan the ten staff slots in the wide-format data.
# -----------------------------------------------------------------------------
occ <- lapply(1:10, function(i) col_first(d, paste0("当事者職種_", i)))
NURSE <- "2"
NURSE_BROAD <- c("2", "3", "13")   # Nurse + associate nurse + midwife (broad sensitivity cohort)
has_occ <- function(codes) Reduce(`|`, lapply(occ, function(o) !is.na(o) & o %in% codes))
n_party <- Reduce(`+`, lapply(occ, function(o) as.integer(!is.na(o))))
cohort_nurse <- has_occ(NURSE)          # Cohort A: any staff member is a nurse

# Cohort/staff flags for sensitivity analyses and summaries; no filtering here.
cohort_wide        <- has_occ(NURSE_BROAD)                       # Include associate nurses/midwives; expected 28,300 before severity exclusion
nurse_slot1        <- !is.na(occ[[1]]) & occ[[1]] == NURSE       # First staff slot is a nurse (sensitivity subset)
single_staff_nurse <- cohort_nurse & n_party == 1                # Sole recorded staff member is a nurse; expected 23,402
n_nurses <- Reduce(`+`, lapply(occ, function(o) as.integer(!is.na(o) & o == NURSE)))  # Number of nurses among recorded staff
# Broad-cohort reports with no nurse (associate nurses/midwives only) have no
# source for pick_nurse(). Use pick_wide() to retain their staff covariates.
wide_only <- cohort_wide & !cohort_nurse                        # Expected 374 reports (=28,300-27,926)

# Attribute staff variables to the lowest-numbered nurse. This differs from
# nurse_slot1: if slot 1 is not a nurse, use the first nurse in a later slot.
build_first_idx <- function(codes) {
  out <- rep(NA_integer_, nrow(d))
  for (i in 10:1) {
    isn <- !is.na(occ[[i]]) & occ[[i]] %in% codes
    out[isn] <- i
  }
  out
}
first_nurse_idx <- build_first_idx(NURSE)
# Broad-cohort attribution uses the lowest-numbered nurse/associate nurse/midwife.
# Unlike first_nurse_idx, it is non-NA for wide_only reports with codes 3 or 13.
first_wide_idx <- build_first_idx(NURSE_BROAD)

pick_by_idx <- function(stem, idx) {
  cols <- lapply(1:10, function(i) col_first(d, paste0(stem, "_", i)))
  out  <- rep(NA_character_, nrow(d))
  for (i in 1:10) {
    sel <- !is.na(idx) & idx == i
    out[sel] <- cols[[i]][sel]
  }
  out
}
pick_nurse <- function(stem) pick_by_idx(stem, first_nurse_idx)
pick_wide  <- function(stem) pick_by_idx(stem, first_wide_idx)   # Lowest-numbered nurse/associate nurse/midwife; no occupation priority

# Experience and tenure: years*12 + months. Include the months remainder to avoid
# truncation. Keep the exp_yr name for compatibility, with values based on total months.
combine_months <- function(yr, mo) {
  out <- ifelse(is.na(yr), 0, yr) * 12 + ifelse(is.na(mo), 0, mo)
  out[is.na(yr) & is.na(mo)] <- NA_real_   # NA only if both years and months are missing; otherwise treat a missing part as zero
  out
}
exp_yr_part    <- num(pick_nurse("当事者職種経験（年数）"))
exp_mo_part    <- num(pick_nurse("当事者職種経験（月数）"))
tenure_yr_part <- num(pick_nurse("当事者部署配属期間（年数）"))
tenure_mo_part <- num(pick_nurse("当事者部署配属期間（月数）"))
exp_months     <- combine_months(exp_yr_part, exp_mo_part)
tenure_months  <- combine_months(tenure_yr_part, tenure_mo_part)
exp_years_cont <- exp_months / 12          # Continuous years for descriptive statistics
exp_yr         <- exp_years_cont           # Compatibility name; includes fractional years from months

night   <- num(pick_nurse("直前１週間の当直・夜勤回数")); night[night == 8] <- NA
stopifnot("night (night/on-call shifts in the preceding week): non-NA values must be within 0:7 after recoding 8=Unknown to NA" =
            all(night %in% 0:7 | is.na(night)))
wkhours <- num(pick_nurse("直前１週間の勤務時間"));       wkhours[wkhours > 168] <- NA
wkstyle <- pick_nurse("勤務形態")

work_shift <- factor(case_when(
  wkstyle == "8"  ~ "Two-shift",
  wkstyle == "9"  ~ "Three-shift",
  wkstyle == "10" ~ "Four-shift",
  wkstyle == "11" ~ "No shift system",
  wkstyle == "12" ~ "Unknown",
  wkstyle %in% as.character(0:7) ~ "Unknown (code contamination)",
  TRUE ~ NA_character_
), levels = c("Two-shift", "Three-shift", "Four-shift", "No shift system",
              "Unknown (code contamination)", "Unknown"))

# -----------------------------------------------------------------------------
# Broad-cohort staff attribution: wide_only reports (374) have no nurse, so
# pick_nurse() would assign Unknown staff covariates and confound changes in cohort
# composition with changes in covariates. Repeat attribution using pick_wide(),
# the lowest-numbered nurse/associate nurse/midwife, with identical fixed cutpoints
# for night frequency, weekly hours, experience, and tenure, and the same shift logic.
exp_yr_part_w    <- num(pick_wide("当事者職種経験（年数）"))
exp_mo_part_w    <- num(pick_wide("当事者職種経験（月数）"))
tenure_yr_part_w <- num(pick_wide("当事者部署配属期間（年数）"))
tenure_mo_part_w <- num(pick_wide("当事者部署配属期間（月数）"))
exp_months_w     <- combine_months(exp_yr_part_w, exp_mo_part_w)
tenure_months_w  <- combine_months(tenure_yr_part_w, tenure_mo_part_w)

night_w   <- num(pick_wide("直前１週間の当直・夜勤回数")); night_w[night_w == 8] <- NA
stopifnot("night_w (night/on-call shifts in the preceding week, wide cohort): non-NA values must be within 0:7 after recoding 8=Unknown to NA" =
            all(night_w %in% 0:7 | is.na(night_w)))
wkhours_w <- num(pick_wide("直前１週間の勤務時間")); wkhours_w[wkhours_w > 168] <- NA
wkstyle_w <- pick_wide("勤務形態")

work_shift_w <- factor(case_when(
  wkstyle_w == "8"  ~ "Two-shift",
  wkstyle_w == "9"  ~ "Three-shift",
  wkstyle_w == "10" ~ "Four-shift",
  wkstyle_w == "11" ~ "No shift system",
  wkstyle_w == "12" ~ "Unknown",
  wkstyle_w %in% as.character(0:7) ~ "Unknown (code contamination)",
  TRUE ~ NA_character_
), levels = c("Two-shift", "Three-shift", "Four-shift", "No shift system",
              "Unknown (code contamination)", "Unknown"))

# -----------------------------------------------------------------------------
# Outcomes, age, sex, and incident classification.
# -----------------------------------------------------------------------------
jiko   <- num(col_first(d, "事故の程度"))   # 1=death, 2=high disability probability, 3=low probability, 4=no disability, 5=no harm, 6=unknown
chiryo <- num(col_first(d, "治療の程度"))   # 1=none, 2=minor, 3=intensive, 4=unknown
year   <- num(col_first(d, "報告年"))
age    <- num(col_first(d, "患者の年齢"))   # Ten-year bands: 1=under 10 through 11=100s
sex_n  <- num(col_first(d, "患者の性別"))
gaiyo  <- num(col_first(d, "概要"))
shurui <- num(col_first(d, "種類"))

outcome_ok <- !is.na(jiko) & jiko != 6      # Main analysis filter: exclude unknown accident severity

# Incident setting for exploratory descriptions: ward, critical care, outpatient, other.
ward <- flag(d, "病室")
icu  <- flag(d, "ＩＣＵ") | flag(d, "ＣＣＵ") | flag(d, "ＮＩＣＵ")
outp <- flag_outpatient(d)
setting <- factor(case_when(
  ward ~ "Ward", icu ~ "ICU/CCU/NICU", outp ~ "Outpatient", TRUE ~ "Other/unknown"
), levels = c("Ward", "ICU/CCU/NICU", "Outpatient", "Other/unknown"))
# Fourteen pre-incident patient-state flags proxy patient vulnerability in place of disease names.
vuln_cols <- c("意識障害", "下肢障害", "構音障害", "視覚障害", "床上安静", "上肢障害",
               "睡眠中", "精神障害", "聴覚障害", "認知症・健忘", "歩行障害",
               "麻酔中・麻酔前後", "薬剤の影響下", "その他特記する心身状態あり")
vuln_flags <- lapply(vuln_cols, function(cn) flag(d, cn))
patient_vulnerable <- Reduce(`|`, vuln_flags)   # Any flag present: summary for Table 1

# Four contributing-factor groups: staff behavior, human factors, environment/equipment, other.
fac_behavior <- !is.na(col_first(d, "発生要因_当事者の行動に関わる要因"))
fac_human    <- !is.na(col_first(d, "発生要因_ヒューマンファクター"))
fac_env      <- !is.na(col_first(d, "発生要因_環境・設備機器"))
fac_other    <- !is.na(col_first(d, "発生要因_その他"))
mkyn <- function(x) factor(ifelse(x, "Yes", "No"), levels = c("No", "Yes"))

# English slugs for individual Yes/No patient-state factors in d2.
# Keep the aggregate vulnerable_f based on patient_vulnerable.
vuln_en <- c(
  "意識障害" = "impaired_consciousness", "下肢障害" = "lower_limb_disorder",
  "構音障害" = "dysarthria", "視覚障害" = "visual_impairment",
  "床上安静" = "bed_rest", "上肢障害" = "upper_limb_disorder",
  "睡眠中" = "sleeping", "精神障害" = "psychiatric_disorder",
  "聴覚障害" = "hearing_impairment", "認知症・健忘" = "dementia_amnesia",
  "歩行障害" = "gait_disorder", "麻酔中・麻酔前後" = "perioperative_anesthesia",
  "薬剤の影響下" = "drug_influence", "その他特記する心身状態あり" = "other_notable_condition"
)
stopifnot("vuln_en names must exactly match vuln_cols (14 flags)" =
            setequal(names(vuln_en), vuln_cols))
vuln_yn <- setNames(lapply(vuln_flags, mkyn), paste0("vuln_", unname(vuln_en[vuln_cols])))

# -----------------------------------------------------------------------------
# English scene labels use output/bunruihyo_種類_発生場面_事例の内容.csv.
# Determine n>=50 in the main cohort (cohort_nurse & outcome_ok). Pool smaller
# scenes as "Pooled scenes (n<50)" and missing values as "Unknown" so neither
# silently disappears from denominators.
# -----------------------------------------------------------------------------
basho_code <- num(col_first(d, "発生場面"))
basho_en <- c(
  "1"="Order entry: create plan/instruction", "2"="Order entry: change plan/instruction",
  "3"="Order entry: create instruction", "4"="Order entry: change instruction",
  "5"="Order entry: change prescription", "6"="Order entry: create prescription",
  "7"="Topical application", "8"="Topical drug product management",
  "9"="Topical drug dispensing", "10"="Management", "11"="Inhalation",
  "12"="Blood product management", "13"="Verbal plan/instruction",
  "14"="Verbal plan/instruction change", "15"="Verbal instruction",
  "16"="Verbal instruction change", "17"="Verbal prescription change",
  "18"="Verbal prescription instruction", "19"="Suppository", "20"="In use",
  "21"="Implementation", "22"="During implementation",
  "23"="Handwritten plan/instruction creation", "24"="Handwritten plan/instruction change",
  "25"="Handwritten instruction creation", "26"="Handwritten instruction change",
  "27"="Handwritten prescription change", "28"="Handwritten prescription creation",
  "29"="Preparation", "30"="Product dispensing/delivery", "31"="Intravenous injection",
  "32"="Central venous injection", "33"="Injectable drug product management",
  "34"="Injectable drug dispensing", "35"="Nasal/ear/eye drops", "36"="Arterial injection",
  "37"="Oral medication", "38"="Oral drug product management", "39"="Oral drug dispensing",
  "40"="Subcutaneous/intramuscular injection", "41"="Peripheral IV infusion",
  "42"="Medication preparation", "43"="Other management-related scene",
  "44"="Other plan/instruction-related scene", "45"="Other instruction-related scene",
  "46"="Other treatment/procedure-related scene", "47"="Other preparation-related scene",
  "48"="Other prescription-related scene", "49"="Other product management-related scene",
  "50"="Other dispensing-related scene", "51"="Other transfusion test-related scene",
  "52"="Other transfusion administration-related scene", "53"="Other transfusion preparation-related scene",
  "54"="Other medication-related scene"
)
main_mask      <- cohort_nurse & outcome_ok       # Main cohort defines the pooling threshold
basho_tab_main <- table(basho_code[main_mask])
basho_keep     <- names(basho_tab_main)[basho_tab_main >= 50]
basho_keep     <- basho_keep[order(as.integer(basho_keep))]
basho_lv       <- c(unname(basho_en[basho_keep]), "Pooled scenes (n<50)", "Unknown")
basho_f <- factor(case_when(
  is.na(basho_code) ~ "Unknown",
  as.character(basho_code) %in% basho_keep ~ unname(basho_en[as.character(basho_code)]),
  TRUE ~ "Pooled scenes (n<50)"
), levels = basho_lv)

# -----------------------------------------------------------------------------
# Time codes 1-12 are two-hour bins starting at 00:00; code 13 (unknown) is NA in the RDS.
# Retain raw time_code in d2 for imputation rather than reverse-mapping the display
# labels time_bin/time_shift, which could change independently of the codes.
# -----------------------------------------------------------------------------
time_code <- num(col_first(d, "発生時間帯"))
time_bin_en <- c(
  "1"="00:00-01:59", "2"="02:00-03:59", "3"="04:00-05:59", "4"="06:00-07:59",
  "5"="08:00-09:59", "6"="10:00-11:59", "7"="12:00-13:59", "8"="14:00-15:59",
  "9"="16:00-17:59", "10"="18:00-19:59", "11"="20:00-21:59", "12"="22:00-23:59"
)
time_bin <- factor(
  ifelse(is.na(time_code), "Unknown", unname(time_bin_en[as.character(time_code)])),
  levels = c(unname(time_bin_en[as.character(1:12)]), "Unknown")
)
# Fixed time-of-day groups for regression and stratification.
time_shift <- factor(case_when(
  is.na(time_code)    ~ "Unknown",
  time_code %in% 5:8  ~ "Day (08:00-15:59)",
  time_code %in% 9:12 ~ "Evening (16:00-23:59)",
  time_code %in% 1:4  ~ "Night (00:00-07:59)"
), levels = c("Day (08:00-15:59)", "Evening (16:00-23:59)", "Night (00:00-07:59)", "Unknown"))

# -----------------------------------------------------------------------------
# Weekday class: 1=weekday, 2=weekend/holiday.
# -----------------------------------------------------------------------------
weekday_code <- col_first(d, "曜日区分")
daytype <- factor(case_when(
  is.na(weekday_code) ~ "Unknown",
  weekday_code == "1" ~ "Weekday",
  weekday_code == "2" ~ "Weekend/holiday"
), levels = c("Weekday", "Weekend/holiday", "Unknown"))

d2 <- tibble(
  id = col_first(d, "事例ID"),
  cohort_nurse, outcome_ok, n_party,
  cohort_wide, nurse_slot1, single_staff_nurse, n_nurses, wide_only,
  year, jiko, chiryo,
  age, sex_n, gaiyo, shurui,
  exp_yr, exp_years_cont, exp_months, tenure_months, night, wkhours, work_shift,
  # Broad-cohort staff variables; derive grouped versions below using identical fixed cutpoints.
  exp_months_w, tenure_months_w, night_w, wkhours_w, work_shift_w,
  basho_code, basho_f, time_bin, time_shift, time_code, daytype,
  setting, patient_vulnerable,
  !!!vuln_yn,
  fac_behavior = mkyn(fac_behavior), fac_human = mkyn(fac_human),
  fac_env = mkyn(fac_env), fac_other = mkyn(fac_other)
) %>%
  mutate(
    # Outcomes: death is always included by OR.
    severe   = (jiko == 1) | (jiko %in% c(2, 3) & !is.na(chiryo) & chiryo == 3),
    death    = jiko == 1,
    severe_a = jiko %in% c(1, 2),   # Secondary outcome

    # Missing treatment intensity and severity bounds for sensitivity analysis.
    tx_missing    = is.na(chiryo),                       # Missing treatment intensity; expected 18.3% in the main cohort
    sev_ambiguous = jiko %in% c(2, 3) & is.na(chiryo),   # Treated as non-severe because treatment intensity is missing; expected 1,530
    severe_lower  = severe,                              # Primary definition: missing treatment intensity counts as non-severe (lower bound)
    severe_upper  = severe | sev_ambiguous,               # Upper bound: ambiguous reports count as severe

    # Three age groups: pediatric 1-2, adult 3-7, older adult 8-11 (70+).
    age_grp = factor(case_when(
      age %in% 1:2  ~ "Pediatric (0-19)",
      age %in% 3:7  ~ "Adult (20-69)",
      age %in% 8:11 ~ "Older adult (70+)"
    ), levels = c("Pediatric (0-19)", "Adult (20-69)", "Older adult (70+)")),
    # Sensitivity threshold: older adults aged 60+ (codes 7-11).
    elderly60 = mkyn(!is.na(age) & age >= 7),
    # Explicit Unknown retains missing-age rows in regression; age_grp is unchanged.
    age_grp2 = factor(ifelse(is.na(age_grp), "Unknown", as.character(age_grp)),
                       levels = c(levels(age_grp), "Unknown")),

    # Age groups with a 60+ boundary: pediatric 1-2, adult 3-6 (20-59), older adult 7-11.
    # Include Unknown with no NAs; leave age_grp/age_grp2/elderly60 unchanged.
    age_grp60 = factor(case_when(
      is.na(age)    ~ "Unknown",
      age %in% 1:2  ~ "Pediatric (0-19)",
      age %in% 3:6  ~ "Adult (20-59)",
      age %in% 7:11 ~ "Older adult (60+)"
    ), levels = c("Pediatric (0-19)", "Adult (20-59)", "Older adult (60+)", "Unknown")),

    sex = factor(case_when(sex_n == 1 ~ "Male", sex_n == 2 ~ "Female"),
                 levels = c("Male", "Female")),
    # Explicit Unknown for regression; sex retains its original levels.
    sex2 = factor(ifelse(is.na(sex), "Unknown", as.character(sex)),
                  levels = c(levels(sex), "Unknown")),
    gaiyo_f  = factor(unname(gaiyo_en[as.character(gaiyo)]), levels = gaiyo_lv),
    shurui_f = factor(unname(shurui_en[as.character(shurui)]), levels = unname(shurui_en)),

    jiko_f = factor(case_when(
      jiko == 1 ~ "Death", jiko == 2 ~ "High probability of disability",
      jiko == 3 ~ "Low probability of disability", jiko == 4 ~ "No disability",
      jiko == 5 ~ "No harm"
    ), levels = c("Death", "High probability of disability",
                  "Low probability of disability", "No disability", "No harm")),
    chiryo_f = factor(case_when(
      chiryo == 1 ~ "None", chiryo == 2 ~ "Minor", chiryo == 3 ~ "Intensive"
    ), levels = c("None", "Minor", "Intensive")),

    severe_f   = factor(ifelse(severe, "Severe", "Non-severe"), levels = c("Non-severe", "Severe")),
    severe_i   = as.integer(severe),
    severe_a_f = factor(ifelse(severe_a, "Severe (a)", "Non-severe (a)"),
                        levels = c("Non-severe (a)", "Severe (a)")),
    death_f    = factor(ifelse(death, "Death", "Alive"), levels = c("Alive", "Death")),
    vulnerable_f = mkyn(patient_vulnerable),

    # -------------------------------------------------------------------------
    # Fixed cutpoints avoid subset-specific quantiles that make estimates incomparable.
    # Retain missing observations as an explicit "Unknown" category, leaving no NAs.
    # -------------------------------------------------------------------------
    night_grp = factor(case_when(
      is.na(night)     ~ "Unknown",
      night == 0       ~ "0",
      night %in% c(1, 2) ~ "1-2",
      night %in% c(3, 4) ~ "3-4",
      night %in% 5:7   ~ "5-7"
    ), levels = c("0", "1-2", "3-4", "5-7", "Unknown")),

    wkhours_grp = factor(case_when(
      is.na(wkhours)    ~ "Unknown",
      wkhours <= 40     ~ "<=40",
      wkhours <= 50     ~ "41-50",
      wkhours <= 60     ~ "51-60",
      TRUE              ~ ">60"
    ), levels = c("<=40", "41-50", "51-60", ">60", "Unknown")),

    # Below 12 months is "<1 year"; then group floor(months/12) into 1-2/3-5/6-10/11+.
    exp_grp = factor(case_when(
      is.na(exp_months) ~ "Unknown",
      exp_months < 12    ~ "<1 year",
      floor(exp_months / 12) %in% 1:2  ~ "1-2 years",
      floor(exp_months / 12) %in% 3:5  ~ "3-5 years",
      floor(exp_months / 12) %in% 6:10 ~ "6-10 years",
      floor(exp_months / 12) >= 11     ~ ">=11 years"
    ), levels = c("<1 year", "1-2 years", "3-5 years", "6-10 years", ">=11 years", "Unknown")),

    tenure_grp = factor(case_when(
      is.na(tenure_months) ~ "Unknown",
      tenure_months < 12    ~ "<1 year",
      floor(tenure_months / 12) %in% 1:2 ~ "1-2 years",
      floor(tenure_months / 12) %in% 3:5 ~ "3-5 years",
      floor(tenure_months / 12) >= 6     ~ ">=6 years"
    ), levels = c("<1 year", "1-2 years", "3-5 years", ">=6 years", "Unknown")),

    # Broad-cohort staff groups use exactly the main-analysis cutpoints so that
    # estimates remain comparable across subsets. work_shift_w is already categorical
    # and needs no further grouping.
    # -------------------------------------------------------------------------
    night_grp_w = factor(case_when(
      is.na(night_w)     ~ "Unknown",
      night_w == 0       ~ "0",
      night_w %in% c(1, 2) ~ "1-2",
      night_w %in% c(3, 4) ~ "3-4",
      night_w %in% 5:7   ~ "5-7"
    ), levels = c("0", "1-2", "3-4", "5-7", "Unknown")),

    wkhours_grp_w = factor(case_when(
      is.na(wkhours_w)    ~ "Unknown",
      wkhours_w <= 40     ~ "<=40",
      wkhours_w <= 50     ~ "41-50",
      wkhours_w <= 60     ~ "51-60",
      TRUE                ~ ">60"
    ), levels = c("<=40", "41-50", "51-60", ">60", "Unknown")),

    exp_grp_w = factor(case_when(
      is.na(exp_months_w) ~ "Unknown",
      exp_months_w < 12    ~ "<1 year",
      floor(exp_months_w / 12) %in% 1:2  ~ "1-2 years",
      floor(exp_months_w / 12) %in% 3:5  ~ "3-5 years",
      floor(exp_months_w / 12) %in% 6:10 ~ "6-10 years",
      floor(exp_months_w / 12) >= 11     ~ ">=11 years"
    ), levels = c("<1 year", "1-2 years", "3-5 years", "6-10 years", ">=11 years", "Unknown")),

    tenure_grp_w = factor(case_when(
      is.na(tenure_months_w) ~ "Unknown",
      tenure_months_w < 12    ~ "<1 year",
      floor(tenure_months_w / 12) %in% 1:2 ~ "1-2 years",
      floor(tenure_months_w / 12) %in% 3:5 ~ "3-5 years",
      floor(tenure_months_w / 12) >= 6     ~ ">=6 years"
    ), levels = c("<1 year", "1-2 years", "3-5 years", ">=6 years", "Unknown"))
  )

# -----------------------------------------------------------------------------
# Main cohort: cohort A with known accident severity. Derivations use all d2 rows,
# so development fallbacks retain variation rather than overwriting with dummy
# constants that could collapse grouping variables to one level.
# -----------------------------------------------------------------------------
co <- d2 %>% filter(cohort_nurse, outcome_ok)

# Synthetic data may leave cohort A nearly empty; broaden it in stages for pipeline checks.
DEV_DUMMY <- !prod && nrow(co) < 20
if (DEV_DUMMY) {
  co <- d2 %>% filter(outcome_ok)
  if (nrow(co) < 5) co <- d2
}

# -----------------------------------------------------------------------------
# Inclusion-flow counts and scalar summaries.
# -----------------------------------------------------------------------------
n_all        <- nrow(d2)
n_cohort_any <- sum(d2$cohort_nurse, na.rm = TRUE)
n_excl_unk   <- sum(d2$cohort_nurse & !d2$outcome_ok, na.rm = TRUE)
N            <- if (DEV_DUMMY) nrow(co) else sum(d2$cohort_nurse & d2$outcome_ok, na.rm = TRUE)
n_severe     <- sum(co$severe)
n_severe_a   <- sum(co$severe_a)
n_death      <- sum(co$death)
pct_sev      <- pct1(n_severe, N)
pct_sev_a    <- pct1(n_severe_a, N)
pct_death    <- pct1(n_death, N)

# -----------------------------------------------------------------------------
# Save figures to output/ as 300 dpi PNG (ragg) and vector SVG.
# -----------------------------------------------------------------------------
save_fig <- function(plot, name, w = 9, h = 5.2) {
  dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
  base <- file.path(OUTDIR, paste0(PREFIX, "_", name))
  ggsave(paste0(base, ".png"), plot, width = w, height = h, dpi = 300,
         device = ragg::agg_png, bg = "white")
  ggsave(paste0(base, ".svg"), plot, width = w, height = h,
         device = svglite::svglite, bg = "white")
  invisible(c(png = paste0(base, ".png"), svg = paste0(base, ".svg")))
}

# -----------------------------------------------------------------------------
# Figure 1: report frequency versus severe-outcome proportion by incident type (n>=50).
# -----------------------------------------------------------------------------
build_fig1_data <- function(min_n = 50) {
  x <- co %>% filter(!is.na(shurui_f))
  tab <- x %>% group_by(shurui_f) %>%
    summarise(n = n(), severe_n = sum(severe), severe_rate = mean(severe), .groups = "drop") %>%
    filter(n >= min_n)
  tab %>% mutate(
    freq_rank = rank(-n, ties.method = "average"),
    severity_rank = rank(-severe_rate, ties.method = "average")
  ) %>% arrange(desc(n))
}

# -----------------------------------------------------------------------------
# Spearman correlation and 95% CI for Figure 2.
# cor.test(method="spearman") does not return confidence intervals, regardless of ties
# or exact settings (conf.int is only available for Pearson). Use Fisher's z transform
# with standard error sqrt((1 + rho^2/2)/(n - 3)), without another package dependency.
# exact=FALSE uses a normal approximation for the p-value because ties prevent an exact test.
# -----------------------------------------------------------------------------
spearman_ci <- function(x, y, conf.level = 0.95) {
  ok  <- complete.cases(x, y)
  n   <- sum(ok)
  rho <- if (n >= 2) suppressWarnings(cor(x[ok], y[ok], method = "spearman")) else NA_real_
  p   <- if (n >= 3) {
    tryCatch(
      suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE)$p.value),
      error = function(e) NA_real_)
  } else NA_real_

  if (is.na(rho) || n < 4) {
    lo <- NA_real_
    hi <- NA_real_
  } else {
    z  <- atanh(rho)
    se <- sqrt((1 + rho^2 / 2) / (n - 3))
    zc <- qnorm(1 - (1 - conf.level) / 2)
    lo <- tanh(z - zc * se)
    hi <- tanh(z + zc * se)
  }

  list(rho = rho, lo = lo, hi = hi, p = p, n = n, conf.level = conf.level,
       method = "Fisher z transformation with Bonett-Wright standard error")
}

message(sprintf(
  "[derive_cohort] %s: N_all=%s, cohort_nurse=%s, excl_unknown_severity=%s, N=%s; severe=%d (%s%%) death=%d (%s%%)",
  PREFIX, f_n(n_all), f_n(n_cohort_any), f_n(n_excl_unk), f_n(N), n_severe, pct_sev, n_death, pct_death))
