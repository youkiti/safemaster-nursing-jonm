# =============================================================================
# naiyo_top6.R — Exploratory descriptive breakdown of incident content within
# the six incident types with the highest severe-outcome proportions.
#
# Summarize ECG/blood pressure monitoring (n=86), tracheal/oral suctioning (n=65),
# meal assistance (n=137), during meal (n=382), oral intake (n=151), and tube feeding
# (n=54), with Overall, Non-severe, Severe, Difference, and 95% CI columns.
#
# Sub-classification means the coded incident-content column (column 260).
# The classification sheet contains 137 type, 54 setting, and 156 content codes.
# Content describes subtypes; setting codes concern ordering, dispensing, and
# injection processes and do not describe subtypes of meals or suctioning.
# Coded content (column 260) and free text (column 273) share a column name.
# Select the same-name column with the highest numeric-code share and validate
# codes against 1..156 rather than relying on column positions.
#
# Keep these descriptive derivations local: cohort-script fingerprints invalidate
# caches for four primary and ten sensitivity models, including imputation (m=20).
# No model refitting is needed for these summaries.
#
# Table 1 reports one variable-level SMD and its 95% CI for categorical variables,
# using gtsummary add_difference(everything() ~ "smd"). To show level-specific
# differences, each row instead reports Severe% minus Non-severe% in percentage
# points, with a Newcombe hybrid score CI for two independent proportions.
# A footnote also reports the variable-level SMD and CI using the Table 1 method.
# The additional within-row severe rate can be omitted by setting
# naiyo_breakdown_table(..., with_row_rate = FALSE).
# Validate the six reference counts (86/65/137/382/151/54) against production data;
# stop on mismatch to avoid summarizing the wrong classification.
#
# Usage:
#   Rscript 91_naiyo_top6_tests.R  # Data-free base R tests; run first.
#   Rscript naiyo_top6.R --prod   # Production r19; writes output/prod_naiyo_top6.{md,csv}.
#   Rscript naiyo_top6.R          # Synthetic 100-row smoke check; count mismatches warn.
#   source("naiyo_top6.R")        # Defines functions; sys.nframe() guards main().
#
# Outputs (output/ is ignored by git):
#   <prefix>_naiyo_top6.md         — Six tables, footnotes, and validation results.
#   <prefix>_naiyo_top6.csv        — Machine-readable rows stacked by incident type.
#   <prefix>_naiyo_labels_top6.csv — Observed content codes with Japanese and English labels.
# =============================================================================

# -----------------------------------------------------------------------------
# Resolve paths using the .safemaster-root marker.
# -----------------------------------------------------------------------------
find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}

naiyo_paths <- function(root = find_root()) {
  proj <- file.path(root, "projects", "nursing_incidents")
  list(
    proj      = proj,
    derive    = file.path(proj, "analysis", "derive_cohort.R"),
    outdir    = file.path(proj, "output"),
    bunruihyo = file.path(proj, "output", "bunruihyo_種類_発生場面_事例の内容.csv")
  )
}

# -----------------------------------------------------------------------------
# Six target incident types, listed by decreasing severe-outcome proportion.
# code uses the classification-sheet type codes.
# n_expected contains reference counts checked against production data by verify_top6().
# -----------------------------------------------------------------------------
TOP6_SHURUI <- data.frame(
  code       = c(80L, 33L, 77L, 78L, 40L, 39L),
  label_ja   = c("心電図・血圧モニター", "気管内・口腔内吸引", "食事介助",
                 "食事中", "経口摂取", "経管栄養"),
  label_en   = c("ECG/blood pressure monitor", "Tracheal/oral suctioning", "Meal assistance",
                 "During meal", "Oral intake", "Tube feeding"),
  n_expected = c(86L, 65L, 137L, 382L, 151L, 54L),
  stringsAsFactors = FALSE
)

# -----------------------------------------------------------------------------
# Small formatting helpers (base R only; testable without loading cohort data).
# -----------------------------------------------------------------------------
.fn <- function(x) formatC(x, big.mark = ",", format = "d")
# Percentages: avoid ifelse() with a scalar denominator (usually a column total).
# Its output length follows the test length, truncating to one value for scalar d;
# assignment would silently recycle that value and give every row the same percentage.
.pc <- function(n, d) {
  d <- rep_len(d, length(n))
  out <- rep(NA_real_, length(n))
  i <- !is.na(n) & !is.na(d) & d != 0
  out[i] <- 100 * n[i] / d[i]
  out
}
.np <- function(n, d) {
  p <- .pc(n, d)
  ifelse(is.na(p), paste0(.fn(n), " (-)"), sprintf("%s (%.1f)", .fn(n), p))
}
.fmt1 <- function(x) ifelse(is.na(x), "-", sprintf("%.1f", x))

# Markdown tables without a knitr dependency.
md_table <- function(df, align = NULL) {
  if (is.null(align)) align <- c("l", rep("r", ncol(df) - 1))
  stopifnot(length(align) == ncol(df))
  esc <- function(s) gsub("|", "\\|", ifelse(is.na(s), "", as.character(s)), fixed = TRUE)
  body <- if (nrow(df) == 0) character(0) else apply(
    as.matrix(as.data.frame(lapply(df, esc), stringsAsFactors = FALSE, check.names = FALSE)), 1,
    function(r) paste0("| ", paste(r, collapse = " | "), " |"))
  sep <- vapply(align, function(a) switch(a, l = ":---", r = "---:", c = ":---:", "---"), character(1))
  c(paste0("| ", paste(esc(names(df)), collapse = " | "), " |"),
    paste0("| ", paste(sep, collapse = " | "), " |"),
    unname(body))
}

# -----------------------------------------------------------------------------
# Statistical helpers: Wilson score intervals and Newcombe hybrid score 95% CIs
# for the difference between two independent proportions (method 10, 1998).
# Avoid Wald intervals: small cells can yield intervals far outside [0,1] or
# zero-width intervals. No external package is needed.
# -----------------------------------------------------------------------------
wilson_ci <- function(x, n, conf = 0.95) {
  if (is.na(x) || is.na(n) || n <= 0) return(c(NA_real_, NA_real_))
  z <- stats::qnorm(1 - (1 - conf) / 2)
  p <- x / n
  den <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / den
  hw  <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  c(max(0, ctr - hw), min(1, ctr + hw))
}

# CI for p1 - p2 (x1/n1 = Severe column proportion; x2/n2 = Non-severe).
newcombe_diff_ci <- function(x1, n1, x2, n2, conf = 0.95) {
  if (any(is.na(c(x1, n1, x2, n2))) || n1 <= 0 || n2 <= 0) return(c(NA_real_, NA_real_))
  p1 <- x1 / n1; p2 <- x2 / n2
  l1u1 <- wilson_ci(x1, n1, conf); l2u2 <- wilson_ci(x2, n2, conf)
  lo <- (p1 - p2) - sqrt((p1 - l1u1[1])^2 + (l2u2[2] - p2)^2)
  hi <- (p1 - p2) + sqrt((l1u1[2] - p1)^2 + (p2 - l2u2[1])^2)
  c(max(-1, lo), min(1, hi))
}

# Variable-level multivariate SMD, using smd::smd as in Table 1 / gtsummary.
# Return NA if the smd package is unavailable.
naiyo_smd <- function(x, g, conf = 0.95) {
  if (!requireNamespace("smd", quietly = TRUE))
    return(list(estimate = NA_real_, conf.low = NA_real_, conf.high = NA_real_,
                note = "package 'smd' not installed"))
  ok <- !is.na(x) & !is.na(g)
  if (length(unique(g[ok])) < 2 || length(unique(x[ok])) < 2)
    return(list(estimate = NA_real_, conf.low = NA_real_, conf.high = NA_real_,
                note = "not estimable (a group or the variable has a single level)"))
  s <- try(smd::smd(x = factor(x[ok]), g = factor(g[ok]), std.error = TRUE), silent = TRUE)
  if (inherits(s, "try-error") || !nrow(s))
    return(list(estimate = NA_real_, conf.low = NA_real_, conf.high = NA_real_,
                note = "not estimable"))
  z <- stats::qnorm(1 - (1 - conf) / 2)
  list(estimate = s$estimate[1],
       conf.low = s$estimate[1] - z * s$std.error[1],
       conf.high = s$estimate[1] + z * s$std.error[1],
       note = NA_character_)
}

# -----------------------------------------------------------------------------
# Identify the coded content column, not its same-name free-text counterpart
# (columns 260 and 273). Positions may vary between data versions.
# Choose the highest numeric-code share and validate the 156-code range.
# d contains raw data with unique column names and "." / "" converted to NA.
# -----------------------------------------------------------------------------
NAIYO_N_CODES <- 156L

resolve_naiyo_code <- function(d, .strict = TRUE) {
  idx <- which(names(d) == "事例の内容" | startsWith(names(d), "事例の内容."))
  if (!length(idx))
    stop("[naiyo] Column '事例の内容' not found (neither coded nor free-text version).", call. = FALSE)

  numshare <- vapply(idx, function(i) {
    v <- d[[i]]; v <- v[!is.na(v)]
    if (!length(v)) return(0)
    mean(grepl("^[0-9]+$", v))
  }, numeric(1))
  pick <- idx[which.max(numshare)]

  if (max(numshare) < 0.95) {
    msg <- sprintf(paste0("[naiyo] Cannot identify the coded '事例の内容' column (highest numeric share: ",
                          "%.1f%%). Only the free-text version may be present."), 100 * max(numshare))
    if (.strict) stop(msg, call. = FALSE) else warning(msg, call. = FALSE)
  }

  code <- suppressWarnings(as.integer(d[[pick]]))
  bad  <- !is.na(code) & (code < 1 | code > NAIYO_N_CODES)
  if (any(bad)) {
    msg <- sprintf("[naiyo] Content codes outside 1..%d: %d records (examples: %s). The wrong column may have been selected.",
                   NAIYO_N_CODES, sum(bad), paste(utils::head(unique(code[bad]), 5), collapse = ", "))
    if (.strict) stop(msg, call. = FALSE) else warning(msg, call. = FALSE)
  }

  list(code = code, column = names(d)[pick], column_index = pick,
       numeric_share = unname(max(numshare)), n_missing = sum(is.na(code)),
       n_levels = length(unique(stats::na.omit(code))))
}

# -----------------------------------------------------------------------------
# Map content codes to Japanese labels from the extracted classification CSV:
# output/bunruihyo_種類_発生場面_事例の内容.csv (137 types / 54 settings / 156 contents).
# Infer columns from values because extracted column order may vary:
# - Variable: contains the incident-content variable name.
# - Code: unique integers in 1..156 within that block; otherwise use row order.
# - Label: the remaining column with the most nonnumeric values.
# If the CSV is missing, use "Code <n>" placeholders: counts do not depend on labels.
# Make this fallback visible through a warning and a Markdown note.
# -----------------------------------------------------------------------------
read_naiyo_labels <- function(path = naiyo_paths()$bunruihyo) {
  if (!file.exists(path)) {
    warning(sprintf(paste0("[naiyo] Classification CSV not found: %s / Japanese content labels will use ",
                           "'Code <n>' placeholders (output/ is ignored by git; the CSV must be available locally)."),
                    path), call. = FALSE)
    return(structure(character(0), source = paste0("(missing) ", path)))
  }
  b <- utils::read.csv(path, fileEncoding = "UTF-8-BOM", check.names = FALSE,
                       colClasses = "character", stringsAsFactors = FALSE)
  if (!nrow(b) || !ncol(b))
    stop("[naiyo] Classification CSV is empty: ", path, call. = FALSE)

  var_col <- names(b)[vapply(b, function(v) sum(trimws(v) == "事例の内容", na.rm = TRUE) > 50, logical(1))]
  if (!length(var_col))
    stop("[naiyo] Cannot find the '事例の内容' block in the classification CSV: ", path, call. = FALSE)
  sub <- b[trimws(b[[var_col[1]]]) == "事例の内容", setdiff(names(b), var_col[1]), drop = FALSE]
  if (!nrow(sub))
    stop("[naiyo] The '事例の内容' block in the classification CSV has zero rows: ", path, call. = FALSE)

  is_code_col <- vapply(sub, function(v) {
    n <- suppressWarnings(as.integer(trimws(v)))
    !anyNA(n) && !anyDuplicated(n) && all(n >= 1 & n <= NAIYO_N_CODES)
  }, logical(1))

  if (any(is_code_col)) {
    codes <- suppressWarnings(as.integer(trimws(sub[[which(is_code_col)[1]]])))
    rest  <- sub[, !is_code_col, drop = FALSE]
  } else {
    # Without an explicit code column, sheet structure defines codes by row order.
    # Require exactly 156 rows before using that fallback.
    if (nrow(sub) != NAIYO_N_CODES)
      stop(sprintf("[naiyo] Classification CSV: content block has no code column and has %d rows (expected %d). Cannot use row order as codes: %s",
                   nrow(sub), NAIYO_N_CODES, path), call. = FALSE)
    codes <- seq_len(nrow(sub))
    rest  <- sub
  }
  if (!ncol(rest)) stop("[naiyo] Classification CSV: cannot identify the label column: ", path, call. = FALSE)
  nonnum <- vapply(rest, function(v) sum(!grepl("^[0-9]*$", trimws(v)), na.rm = TRUE), numeric(1))
  lab <- trimws(rest[[which.max(nonnum)]])

  out <- stats::setNames(lab, as.character(codes))
  attr(out, "source") <- path
  out
}

# -----------------------------------------------------------------------------
# Frozen Japanese labels for all 156 content codes, from the classification
# sheet (sheet4) of the master workbook.
# When the CSV exists, naiyo_labels() checks exact agreement and stops on mismatch.
# This supports use without the ignored output/ directory while detecting
# replacement classification tables.
# -----------------------------------------------------------------------------
NAIYO_JA <- c(
  "1"="データ取違え", "2"="データ紛失", "3"="ドレーン・チューブ類の不適切使用",
  "4"="ルートクランプエラー", "5"="安静指示", "6"="異物の体内残存", "7"="異物混入",
  "8"="医療機器等・医療材料の不適切使用", "9"="医療材料取り違え", "10"="過少投与",
  "11"="過少与薬準備", "12"="過剰投与", "13"="過剰与薬準備", "14"="外出・外泊許可",
  "15"="患者間違い", "16"="患者取違え", "17"="患者体位の誤り", "18"="期限切れ製剤",
  "19"="期限切れ製剤の交付", "20"="規格間違い調剤", "21"="給食の内容の間違い",
  "22"="禁忌薬剤の処方", "23"="禁忌薬剤の投与", "24"="禁忌薬剤の与薬", "25"="禁食指示",
  "26"="空気混入", "27"="計画忘れ又は指示出し忘れ", "28"="計画又は指示の対象患者間違い",
  "29"="計画又は指示の遅延", "30"="計画又は指示内容間違い", "31"="計算・入力・暗記",
  "32"="警報設定忘れ", "33"="結果記入・入力間違い", "34"="結果報告",
  "35"="検査の手技・判定技術の間違い", "36"="検査機器・器具の準備",
  "37"="検体のコンタミネーション", "38"="検体採取時のミス", "39"="検体取り違え",
  "40"="検体取違え", "41"="検体破損", "42"="検体紛失", "43"="故障", "44"="誤飲",
  "45"="誤作動", "46"="誤配膳", "47"="誤嚥", "48"="交付患者間違い", "49"="拘束・抑制",
  "50"="混合間違い", "51"="細菌汚染", "52"="三方活栓操作間違い",
  "53"="使用前の点検・管理ミス", "54"="使用中の点検・管理ミス", "55"="使用方法指示間違い",
  "56"="指示検査の間違い", "57"="指示出し忘れ", "58"="指示遅延", "59"="指示薬剤間違い",
  "60"="指示量間違い", "61"="試薬の間違い", "62"="治療・処置の管理",
  "63"="治療・処置指示間違い", "64"="自己管理薬飲み忘れ・注射忘れ",
  "65"="自己管理薬取違え摂取", "66"="自己抜去", "67"="自然抜去", "68"="実施忘れ",
  "69"="重複処方", "70"="重複投与", "71"="重複与薬", "72"="順番の誤り",
  "73"="処方単位間違い", "74"="処方遅延", "75"="処方忘れ", "76"="処方薬剤間違い",
  "77"="処方量間違い", "78"="処方箋・注射箋鑑査間違い", "79"="消毒・清潔操作の誤り",
  "80"="衝突", "81"="診察・治療・処置等その他の取違え", "82"="数量間違い",
  "83"="切断・破損", "84"="接続はずれ", "85"="接続間違い", "86"="設定条件間違い",
  "87"="設定忘れ", "88"="組み立て", "89"="対象患者指示間違い", "90"="対象患者処方間違い",
  "91"="単位間違い", "92"="単位間違い調剤", "93"="遅延", "94"="中止・延期",
  "95"="中止の忘れ", "96"="調剤忘れ", "97"="転倒", "98"="転落", "99"="点検不良",
  "100"="点検忘れ", "101"="点滴漏れ", "102"="電源入れ忘れ", "103"="投与時間・日付間違い",
  "104"="投与速度速すぎ", "105"="投与速度遅すぎ", "106"="投与方法間違い",
  "107"="投与方法処方間違い", "108"="日程・時間の誤り", "109"="日程間違い", "110"="破損",
  "111"="秤量間違い調剤", "112"="判定間違い", "113"="不必要行為の実施", "114"="部位取違え",
  "115"="分析機器・器具管理", "116"="分包間違い", "117"="閉塞", "118"="保守・点検不良",
  "119"="保守・点検忘れ", "120"="方法（手技）の誤り", "121"="未実施", "122"="未実施・忘れ",
  "123"="未接続", "124"="無投薬", "125"="薬剤・製剤の取り違え交付", "126"="薬剤間違い",
  "127"="薬剤取り違え調剤", "128"="薬袋・ボトルの記載間違い", "129"="与薬時間・日付間違い",
  "130"="その他のドレーン・チューブ類の管理に関する内容",
  "131"="その他のドレーン・チューブ類の使用・管理の指示に関する内容",
  "132"="その他のドレーン・チューブ類の使用に関する内容",
  "133"="その他のドレーン・チューブ類の準備に関する内容",
  "134"="その他の医療機器等・医療材料の管理に関する内容",
  "135"="その他の医療機器等・医療材料の使用に関する内容",
  "136"="その他の医療機器等・医療材料の準備に関する内容",
  "137"="その他の検査の管理に関する内容", "138"="その他の検査の指示に関する内容",
  "139"="その他の検査の実施に関する内容", "140"="その他の検査の準備に関する内容",
  "141"="その他の治療・処置の管理に関する内容", "142"="その他の治療・処置の指示に関する内容",
  "143"="その他の治療・処置の実施に関する内容", "144"="その他の治療・処置の準備に関する内容",
  "145"="その他の処方に関する内容", "146"="その他の製剤管理に関する内容",
  "147"="その他の調剤に関する内容", "148"="その他の輸血管理に関する内容",
  "149"="その他の輸血検査に関する内容", "150"="その他の輸血実施に関する内容",
  "151"="その他の輸血準備に関する内容", "152"="その他の与薬に関する内容",
  "153"="その他の与薬準備に関する内容",
  "154"="その他の療養上の世話の管理・準備・実施に関する内容",
  "155"="その他の療養上の世話の計画又は指示に関する内容",
  "156"="その他の指示出しに関する内容"
)

# English translations, not official translations of the source classification.
# Near-synonymous source codes (39/40 and 121/122) have clarifications to keep
# their labels distinguishable.
NAIYO_EN <- c(
  "1"="Data mix-up", "2"="Data loss", "3"="Inappropriate use of drain/tube",
  "4"="Line clamp error", "5"="Bed-rest instruction", "6"="Retained foreign body",
  "7"="Foreign-body contamination", "8"="Inappropriate use of medical device/material",
  "9"="Medical material mix-up", "10"="Underdose administered",
  "11"="Underdose in medication preparation", "12"="Overdose administered",
  "13"="Overdose in medication preparation", "14"="Outing/overnight-leave permission",
  "15"="Wrong patient", "16"="Patient mix-up", "17"="Incorrect patient positioning",
  "18"="Expired drug product", "19"="Dispensing of expired product",
  "20"="Wrong strength dispensed", "21"="Wrong meal content", "22"="Contraindicated drug prescribed",
  "23"="Contraindicated drug administered", "24"="Contraindicated drug given at the medication step",
  "25"="Nil-by-mouth/fasting instruction", "26"="Air entrainment",
  "27"="Failure to plan or to issue an instruction", "28"="Plan/instruction for the wrong patient",
  "29"="Delayed plan/instruction", "30"="Wrong content of plan/instruction",
  "31"="Calculation/data-entry/recall error", "32"="Failure to set an alarm",
  "33"="Error recording/entering results", "34"="Result reporting",
  "35"="Error in test technique/interpretation", "36"="Preparation of test equipment",
  "37"="Specimen contamination", "38"="Error during specimen collection",
  "39"="Specimen mix-up", "40"="Specimen mix-up, alternate code", "41"="Specimen damage",
  "42"="Specimen loss", "43"="Device failure", "44"="Accidental ingestion",
  "45"="Device malfunction", "46"="Wrong meal tray delivered", "47"="Aspiration",
  "48"="Dispensed to the wrong patient", "49"="Restraint", "50"="Mixing error",
  "51"="Bacterial contamination", "52"="Three-way stopcock operation error",
  "53"="Pre-use check/maintenance error", "54"="In-use check/maintenance error",
  "55"="Wrong instruction on how to use", "56"="Wrong test ordered",
  "57"="Failure to issue an instruction", "58"="Delayed instruction", "59"="Wrong drug ordered",
  "60"="Wrong dose ordered", "61"="Wrong reagent", "62"="Management of treatment/procedure",
  "63"="Wrong treatment/procedure ordered", "64"="Missed self-administered dose/injection",
  "65"="Wrong self-administered drug taken", "66"="Self-removal of tube/line",
  "67"="Spontaneous dislodgement", "68"="Failure to carry out", "69"="Duplicate prescription",
  "70"="Duplicate administration", "71"="Duplicate medication", "72"="Wrong sequence",
  "73"="Wrong unit in prescription", "74"="Delayed prescription", "75"="Failure to prescribe",
  "76"="Wrong drug prescribed", "77"="Wrong amount prescribed",
  "78"="Error checking prescription/injection order", "79"="Error in disinfection/aseptic technique",
  "80"="Collision", "81"="Other mix-up in examination/treatment/procedure",
  "82"="Wrong quantity", "83"="Cutting/breakage", "84"="Disconnection", "85"="Wrong connection",
  "86"="Wrong setting/parameter", "87"="Failure to set", "88"="Assembly",
  "89"="Instruction for the wrong patient", "90"="Prescription for the wrong patient",
  "91"="Wrong unit", "92"="Wrong unit dispensed", "93"="Delay",
  "94"="Discontinuation/postponement", "95"="Failure to discontinue", "96"="Failure to dispense",
  "97"="Fall on the same level", "98"="Fall from a height or bed", "99"="Inadequate inspection",
  "100"="Failure to inspect", "101"="Infusion leak/extravasation", "102"="Failure to switch power on",
  "103"="Wrong time/date of administration", "104"="Infusion rate too fast",
  "105"="Infusion rate too slow", "106"="Wrong route/method of administration",
  "107"="Wrong route/method prescribed", "108"="Wrong schedule/time", "109"="Wrong date",
  "110"="Breakage", "111"="Weighing error in dispensing", "112"="Misinterpretation",
  "113"="Performing an unnecessary act", "114"="Wrong site",
  "115"="Management of analytical equipment", "116"="Unit-dose packaging error", "117"="Occlusion",
  "118"="Inadequate maintenance/inspection", "119"="Failure to maintain/inspect",
  "120"="Error in method/technique", "121"="Not performed", "122"="Not performed/forgotten",
  "123"="Not connected", "124"="Drug omission", "125"="Wrong drug/product dispensed",
  "126"="Wrong drug", "127"="Wrong drug dispensed", "128"="Labelling error on drug bag/bottle",
  "129"="Wrong time/date of medication",
  "130"="Other: drain/tube management", "131"="Other: instructions for drain/tube use/management",
  "132"="Other: drain/tube use", "133"="Other: drain/tube preparation",
  "134"="Other: medical device/material management", "135"="Other: medical device/material use",
  "136"="Other: medical device/material preparation", "137"="Other: test management",
  "138"="Other: test ordering", "139"="Other: test performance", "140"="Other: test preparation",
  "141"="Other: treatment/procedure management", "142"="Other: treatment/procedure ordering",
  "143"="Other: treatment/procedure performance", "144"="Other: treatment/procedure preparation",
  "145"="Other: prescribing", "146"="Other: drug product management", "147"="Other: dispensing",
  "148"="Other: transfusion management", "149"="Other: transfusion testing",
  "150"="Other: transfusion administration", "151"="Other: transfusion preparation",
  "152"="Other: medication administration", "153"="Other: medication preparation",
  "154"="Other: care/ADL support management, preparation or performance",
  "155"="Other: care/ADL support planning or instruction", "156"="Other: issuing instructions"
)

stopifnot(
  "NAIYO_JA must cover codes 1..156" =
    identical(sort(as.integer(names(NAIYO_JA))), seq_len(NAIYO_N_CODES)),
  "NAIYO_EN must cover exactly the same codes as NAIYO_JA" =
    setequal(names(NAIYO_EN), names(NAIYO_JA)),
  "every incident-content code needs a non-empty English label" =
    all(nzchar(NAIYO_EN)) && all(nzchar(NAIYO_JA))
)

# Display English and Japanese labels together so readers can trace codes
# back to the Japanese classification table.
naiyo_labels <- function(path = naiyo_paths()$bunruihyo, verify = TRUE) {
  src <- "frozen map in naiyo_top6.R (NAIYO_JA / NAIYO_EN)"
  if (isTRUE(verify) && file.exists(path)) {
    from_csv <- read_naiyo_labels(path)
    common <- intersect(names(from_csv), names(NAIYO_JA))
    if (!setequal(names(from_csv), names(NAIYO_JA)))
      stop(sprintf("[naiyo] Classification CSV codes do not match the frozen map (CSV %d / frozen %d): %s",
                   length(from_csv), length(NAIYO_JA), path), call. = FALSE)
    diff <- common[from_csv[common] != NAIYO_JA[common]]
    if (length(diff))
      stop(sprintf(paste0("[naiyo] Japanese labels differ between the classification CSV and frozen map (codes %s; %d differences).",
                          "The classification table may have been replaced: %s"),
                   paste(utils::head(diff, 5), collapse = ", "), length(diff), path), call. = FALSE)
    src <- sprintf("frozen map in naiyo_top6.R (verified against %s)", basename(path))
  } else if (isTRUE(verify)) {
    src <- sprintf("frozen map in naiyo_top6.R (%s not present; not verified against source)",
                   basename(path))
  }
  out <- stats::setNames(sprintf("%s (%s)", NAIYO_EN[names(NAIYO_JA)], NAIYO_JA), names(NAIYO_JA))
  attr(out, "source") <- src
  out
}

naiyo_label <- function(code, labels) {
  lab <- unname(labels[as.character(code)])
  ifelse(is.na(code), "(missing)", ifelse(is.na(lab) | lab == "", paste0("Code ", code), lab))
}

# -----------------------------------------------------------------------------
# Attach content codes to the analysis cohort (a subset of d2).
# Although d and d2 have matching row order, explicitly match unique incident IDs
# to prevent accidental misalignment.
# -----------------------------------------------------------------------------
attach_naiyo_code <- function(co, d, d2, .strict = TRUE) {
  stopifnot("d and d2 have different row counts (expected matching cohort derivation rows)" = nrow(d) == nrow(d2))
  res <- resolve_naiyo_code(d, .strict = .strict)
  if (anyDuplicated(d2$id))
    stop("[naiyo] Incident IDs are not unique. Matching by position is required.", call. = FALSE)
  idx <- match(co$id, d2$id)
  if (anyNA(idx))
    stop("[naiyo] Cohort incident IDs not found in source data: ", sum(is.na(idx)), " records", call. = FALSE)
  co$naiyo_code <- res$code[idx]
  attr(co, "naiyo_resolution") <- res
  co
}

# -----------------------------------------------------------------------------
# Check the six reference counts against production data; stop on mismatches
# to prevent summarizing the wrong classification (warn for synthetic data).
# Also return the ten highest severe-outcome proportions among types with n>=50
# to check whether the six target types are the six highest in the data.
# -----------------------------------------------------------------------------
verify_top6 <- function(co, .strict = TRUE) {
  by_code <- do.call(rbind, lapply(split(co, co$shurui), function(s) data.frame(
    code = s$shurui[1], n = nrow(s), severe = sum(s$severe), stringsAsFactors = FALSE)))
  by_code <- by_code[!is.na(by_code$code), , drop = FALSE]
  by_code$severe_rate <- 100 * by_code$severe / by_code$n

  got <- by_code$n[match(TOP6_SHURUI$code, by_code$code)]
  got[is.na(got)] <- 0L
  mism <- which(got != TOP6_SHURUI$n_expected)
  if (length(mism)) {
    msg <- paste0("[naiyo] Reference counts do not match the data: ",
                  paste(sprintf("%s(code %d): expected %d / observed %d", TOP6_SHURUI$label_ja[mism],
                                TOP6_SHURUI$code[mism], TOP6_SHURUI$n_expected[mism], got[mism]),
                        collapse = "; "))
    if (.strict) stop(msg, call. = FALSE) else warning(msg, call. = FALSE)
  }

  big <- by_code[by_code$n >= 50, , drop = FALSE]
  rank10 <- utils::head(big[order(-big$severe_rate), , drop = FALSE], 10)
  actual_top6 <- utils::head(rank10$code, 6)
  list(n_observed = got, counts = by_code, rank10 = rank10,
       top6_matches = setequal(actual_top6, TOP6_SHURUI$code), actual_top6 = actual_top6)
}

# -----------------------------------------------------------------------------
# Breakdown for one incident type, with the Table 1 column structure.
# sub: analysis-cohort rows for that type, including severe and naiyo_code.
# Return a display data.frame for Markdown/kable, with numeric data in attributes.
# -----------------------------------------------------------------------------
naiyo_breakdown_table <- function(sub, labels, with_row_rate = TRUE, conf = 0.95) {
  n_all <- nrow(sub)
  sev   <- as.logical(sub$severe)
  n_sev <- sum(sev, na.rm = TRUE)
  n_non <- n_all - n_sev

  key <- ifelse(is.na(sub$naiyo_code), NA_integer_, as.integer(sub$naiyo_code))
  lv  <- sort(unique(key[!is.na(key)]))

  rows <- lapply(lv, function(k) {
    ink <- !is.na(key) & key == k
    data.frame(code = k, n = sum(ink), n_sev = sum(ink & sev), n_non = sum(ink & !sev),
               stringsAsFactors = FALSE)
  })
  tab <- if (length(rows)) do.call(rbind, rows) else
    data.frame(code = integer(0), n = integer(0), n_sev = integer(0), n_non = integer(0))
  tab <- tab[order(-tab$n, tab$code), , drop = FALSE]

  n_miss <- sum(is.na(key))
  if (n_miss > 0) {
    tab <- rbind(tab, data.frame(code = NA_integer_, n = n_miss,
                                 n_sev = sum(is.na(key) & sev), n_non = sum(is.na(key) & !sev)))
  }
  stopifnot("Breakdown counts do not sum to the type total" = sum(tab$n) == n_all)
  stopifnot("Severe/Non-severe breakdown counts do not match the totals" =
              sum(tab$n_sev) == n_sev && sum(tab$n_non) == n_non)

  ci <- t(vapply(seq_len(nrow(tab)), function(i)
    newcombe_diff_ci(tab$n_sev[i], n_sev, tab$n_non[i], n_non, conf), numeric(2)))
  tab$pct_all  <- .pc(tab$n, n_all)
  tab$pct_sev  <- .pc(tab$n_sev, n_sev)
  tab$pct_non  <- .pc(tab$n_non, n_non)
  tab$diff_pp  <- tab$pct_sev - tab$pct_non
  tab$ci_low   <- 100 * ci[, 1]
  tab$ci_high  <- 100 * ci[, 2]
  tab$row_rate <- .pc(tab$n_sev, tab$n)
  tab$label    <- naiyo_label(tab$code, labels)

  disp <- data.frame(
    `Sub-classification (事例の内容)` = tab$label,
    Code = ifelse(is.na(tab$code), "-", as.character(tab$code)),
    `Overall, n (%)`    = .np(tab$n, n_all),
    `Non-severe, n (%)` = .np(tab$n_non, n_non),
    `Severe, n (%)`     = .np(tab$n_sev, n_sev),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  if (with_row_rate)
    disp[["Severe rate within row, %"]] <- .fmt1(tab$row_rate)
  disp[["Difference, %pt"]] <- .fmt1(tab$diff_pp)
  disp[["95% CI"]] <- ifelse(is.na(tab$ci_low), "-",
                             sprintf("%.1f, %.1f", tab$ci_low, tab$ci_high))

  total <- data.frame(
    `Sub-classification (事例の内容)` = "**Total**", Code = "-",
    `Overall, n (%)`    = .np(n_all, n_all),
    `Non-severe, n (%)` = .np(n_non, n_non),
    `Severe, n (%)`     = .np(n_sev, n_sev),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  if (with_row_rate) total[["Severe rate within row, %"]] <- .fmt1(.pc(n_sev, n_all))
  total[["Difference, %pt"]] <- "-"
  total[["95% CI"]] <- "-"
  disp <- rbind(disp, total)

  s <- naiyo_smd(naiyo_label(key, labels), ifelse(sev, "Severe", "Non-severe"))
  attr(disp, "numbers") <- tab
  attr(disp, "n")       <- c(overall = n_all, non_severe = n_non, severe = n_sev)
  attr(disp, "smd")     <- s
  disp
}

smd_footnote <- function(s) {
  if (is.na(s$estimate))
    return(sprintf("SMD (whole variable, Table 1 method): not available%s",
                   if (!is.na(s$note)) paste0(" -- ", s$note) else ""))
  sprintf("SMD (whole variable, same method as Table 1): %.3f (95%% CI %.3f, %.3f)",
          s$estimate, s$conf.low, s$conf.high)
}

# -----------------------------------------------------------------------------
# Build all six breakdown tables.
# -----------------------------------------------------------------------------
build_naiyo_top6 <- function(co, labels, with_row_rate = TRUE) {
  lapply(seq_len(nrow(TOP6_SHURUI)), function(i) {
    code <- TOP6_SHURUI$code[i]
    sub  <- co[!is.na(co$shurui) & co$shurui == code, , drop = FALSE]
    list(code = code, label_ja = TOP6_SHURUI$label_ja[i], label_en = TOP6_SHURUI$label_en[i],
         n = nrow(sub),
         table = if (nrow(sub)) naiyo_breakdown_table(sub, labels, with_row_rate) else NULL)
  })
}


# -----------------------------------------------------------------------------
# Assemble machine-readable CSV rows.
# -----------------------------------------------------------------------------
naiyo_csv_rows <- function(tabs) {
  rows <- lapply(tabs, function(t) {
    if (is.null(t$table)) return(NULL)
    num <- attr(t$table, "numbers")
    data.frame(
      shurui_code = t$code, shurui_ja = t$label_ja, shurui_en = t$label_en,
      shurui_n = t$n, naiyo_code = num$code,
      naiyo_label_en = ifelse(is.na(num$code), "(missing)", unname(NAIYO_EN[as.character(num$code)])),
      naiyo_label_ja = ifelse(is.na(num$code), "(missing)", unname(NAIYO_JA[as.character(num$code)])),
      n = num$n, pct_overall = num$pct_all,
      n_non_severe = num$n_non, pct_non_severe = num$pct_non,
      n_severe = num$n_sev, pct_severe = num$pct_sev,
      severe_rate_within_row = num$row_rate,
      diff_pp = num$diff_pp, ci_low = num$ci_low, ci_high = num$ci_high,
      stringsAsFactors = FALSE)
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (!length(rows)) return(NULL)
  do.call(rbind, rows)
}

# -----------------------------------------------------------------------------
# Assemble Markdown report text without writing files, for testability.
# -----------------------------------------------------------------------------
render_naiyo_md <- function(tabs, ver, res, labels, n_cohort, n_severe, prod,
                            stamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S")) {
  L <- c(
    "# Supplementary summary: incident content within the six types with the highest severe-outcome proportions",
    "",
    sprintf("- Data: %s / Main analysis N = %s (severe %s)",
            if (isTRUE(prod)) "Production r19" else "Synthetic 100-row data (smoke check only)",
            .fn(n_cohort), .fn(n_severe)),
    sprintf("- Generated: `analysis/naiyo_top6.R` (%s)", stamp),
    sprintf(paste0("- Sub-classification = `事例の内容` (coded version). Selected column: `%s`",
                   " (column %d in data; numeric share %.1f%%; observed levels %d; missing %s records)"),
            res$column, res$column_index, 100 * res$numeric_share, res$n_levels, .fn(res$n_missing)),
    sprintf("- Japanese label source: %s", attr(labels, "source")),
    "",
    "Column definitions (as in Table 1):",
    "",
    "- `Overall / Non-severe / Severe` = counts and **column %** (denominator: column total, n in the header).",
    "- `Difference, %pt` = Severe column % − Non-severe column % (percentage points). Positive values indicate a higher proportion of that subtype in the severe group.",
    "- `95% CI` = 95% CI for the difference between two independent proportions (Newcombe hybrid score method).",
    "- `Severe rate within row, %` = proportion of severe outcomes within that subtype (row %). Additional column beyond the request (may be omitted).",
    "- The SMD for the whole variable (same measure and method as the Difference column in Table 1) is noted below each table.",
    "",
    "**These summaries are exploratory and descriptive.** Hypotheses were not preregistered, and no adjustment for multiple comparisons was made.",
    "Cell counts are small and intervals are wide; do not draw conclusions from differences in point estimates.",
    "",
    "---", "")

  for (t in tabs) {
    hd <- sprintf("## %s (%s, code %d): n = %s", t$label_ja, t$label_en, t$code, .fn(t$n))
    if (is.null(t$table)) {
      L <- c(L, hd, "", "> No reports match this type (usual for synthetic data).",
             "", "---", "")
      next
    }
    nn <- attr(t$table, "n")
    L <- c(L, hd, "",
           sprintf("Non-severe %s / Severe %s (severe-outcome proportion %.1f%%)",
                   .fn(nn[["non_severe"]]), .fn(nn[["severe"]]),
                   100 * nn[["severe"]] / nn[["overall"]]),
           "",
           md_table(t$table, align = c("l", rep("r", ncol(t$table) - 1))),
           "",
           paste0("> ", smd_footnote(attr(t$table, "smd"))),
           "", "---", "")
  }

  c(L, render_naiyo_verify_md(ver))
}

# Validation: reference counts and the top ten severe-outcome proportions.
render_naiyo_verify_md <- function(ver) {
  top6_ja <- vapply(ver$rank10$code, function(cd) {
    i <- match(cd, TOP6_SHURUI$code)
    if (!is.na(i)) TOP6_SHURUI$label_ja[i] else "-"
  }, character(1))
  c("## Validation", "",
    "Comparison of requested counts with observed data (main analysis cohort):", "",
    md_table(data.frame(
      `Type` = TOP6_SHURUI$label_ja, Code = TOP6_SHURUI$code,
      `Expected n (request)` = TOP6_SHURUI$n_expected, `Observed n` = ver$n_observed,
      `Match` = ifelse(ver$n_observed == TOP6_SHURUI$n_expected, "OK", "**Mismatch**"),
      check.names = FALSE, stringsAsFactors = FALSE),
      align = c("l", "r", "r", "r", "l")),
    "",
    sprintf("Do the six types with the highest severe-outcome proportions among types with n>=50 match the six requested types: **%s**",
            if (isTRUE(ver$top6_matches)) "Match" else "Mismatch (see table below)"),
    "",
    md_table(data.frame(
      Code = ver$rank10$code, `Type` = top6_ja, n = ver$rank10$n,
      `Severe n` = ver$rank10$severe,
      `Severe-outcome proportion %` = sprintf("%.1f", ver$rank10$severe_rate),
      check.names = FALSE, stringsAsFactors = FALSE),
      align = c("r", "l", "r", "r", "r")),
    "",
    "> The Type column shows Japanese names only for the six requested types (`-` otherwise). English names are listed in docs/variable_definitions.md.",
    "")
}

# -----------------------------------------------------------------------------
# main(): load production or synthetic data and write Markdown and CSV tables.
# -----------------------------------------------------------------------------
main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  # Keep prod local: without a global binding, prod <<- ... searches the search
  # path and may find base::prod, whose locked binding cannot be changed.
  # Source the cohort script locally so it can use prod from the calling frame.
  prod <- ("--prod" %in% args)
  p <- naiyo_paths()
  strict <- isTRUE(prod)

  source(p$derive, local = TRUE)   # Load d / d2 / co / N into the main() frame.
  prefix <- if (isTRUE(prod)) "prod" else "synth"
  dir.create(p$outdir, showWarnings = FALSE, recursive = TRUE)

  labels <- naiyo_labels(p$bunruihyo)   # Frozen map; verify against the CSV if present and stop on mismatch.
  co_n   <- attach_naiyo_code(co, d, d2, .strict = strict)
  res    <- attr(co_n, "naiyo_resolution")
  ver    <- verify_top6(co_n, .strict = strict)
  tabs   <- build_naiyo_top6(co_n, labels)

  md_path  <- file.path(p$outdir, paste0(prefix, "_naiyo_top6.md"))
  csv_path <- file.path(p$outdir, paste0(prefix, "_naiyo_top6.csv"))
  lab_path <- file.path(p$outdir, paste0(prefix, "_naiyo_labels_top6.csv"))

  writeLines(render_naiyo_md(tabs, ver, res, labels, nrow(co_n), sum(co_n$severe), prod),
             md_path, useBytes = TRUE)

  csv <- naiyo_csv_rows(tabs)
  if (!is.null(csv)) utils::write.csv(csv, csv_path, row.names = FALSE, fileEncoding = "UTF-8")

  # List content codes observed in the six target types, with bilingual labels.
  used <- if (is.null(csv)) integer(0) else sort(unique(stats::na.omit(csv$naiyo_code)))
  utils::write.csv(data.frame(code = used,
                              label_ja = unname(NAIYO_JA[as.character(used)]),
                              label_en = unname(NAIYO_EN[as.character(used)]),
                              stringsAsFactors = FALSE),
                   lab_path, row.names = FALSE, fileEncoding = "UTF-8")

  message(sprintf("[naiyo_top6] wrote: %s / %s / %s",
                  basename(md_path), basename(csv_path), basename(lab_path)))
  invisible(list(md = md_path, csv = csv_path, labels = lab_path, tables = tabs, verify = ver))
}

# =============================================================================
# Execution guard: sourcing this file does not run main().
# =============================================================================
if (sys.nframe() == 0L) {
  invisible(main())
}
