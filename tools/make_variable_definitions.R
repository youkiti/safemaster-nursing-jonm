# Build the variable definition table (docs/variable_definitions.csv and .md) for the
# columns of the r19 data that the analysis scripts actually read.
#
# Which columns: every string constant in the R scripts under projects/*/analysis/ and
# shared/, and every string literal in the Python scripts there, is matched against the
# column names of the data dictionary. A staff-block column (suffix _1 to _10) counts as
# read when its stem appears (the scripts build these names with paste0(stem, "_", i)).
#
# Where the content comes from:
#   - column definition, type and code list: the data dictionary (sheet 変数辞書);
#   - full code lists of 種類, 発生場面 and 事例の内容: the classification-table CSV that
#     tools/make_bunruihyo.R writes;
#   - English labels of 種類, 発生場面, 事例の内容, 概要 and of the patient-condition flags:
#     the frozen vectors in the analysis scripts (shurui_en, basho_en, gaiyo_en, vuln_en in
#     derive_cohort.R; NAIYO_EN in naiyo_top6.R), evaluated from their source;
#   - all other English names and labels, and code lists the dictionary abbreviates:
#     tools/variable_labels_en.csv;
#   - codes set to NA before analysis: shared/unknown_code_map.csv.
#
# Usage (from the repository root):
#   SAFEMASTER_DICT=/path/to/data_dictionary_r19.xlsx Rscript tools/make_variable_definitions.R

suppressPackageStartupMessages(library(readxl))
`%||%` <- function(a, b) if (is.null(a) || is.na(a)) b else a

root <- normalizePath(".")
while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root)
  root <- dirname(root)
dict_path <- Sys.getenv("SAFEMASTER_DICT")
if (!nzchar(dict_path) || !file.exists(dict_path))
  stop("Set SAFEMASTER_DICT to the path of the r19 data dictionary workbook.")
proj <- file.path(root, "projects", "nursing_incidents")
bunrui_path <- file.path(proj, "output", "bunruihyo_種類_発生場面_事例の内容.csv")
if (!file.exists(bunrui_path))
  stop("Run tools/make_bunruihyo.R first: ", bunrui_path, " is missing.")

dic <- as.data.frame(read_excel(dict_path, sheet = "変数辞書", col_types = "text"))
dic <- dic[!duplicated(dic[["変数名（実列名）"]]), ]   # 事例の内容 appears twice; the first is the code column
cols <- dic[["変数名（実列名）"]]

# ---- 1. Columns read by the scripts --------------------------------------------------
script_files <- c(list.files(file.path(proj, "analysis"), "\\.(R|py)$", full.names = TRUE),
                  list.files(file.path(root, "shared"), "\\.R$", full.names = TRUE))
r_strings <- function(e) {
  if (is.character(e)) return(e)
  if (is.call(e) || is.expression(e) || is.pairlist(e))
    return(unlist(lapply(as.list(e), function(x) if (missing(x)) NULL else r_strings(x))))
  NULL
}
py_strings <- function(path) {
  txt <- paste(readLines(path, encoding = "UTF-8", warn = FALSE), collapse = "\n")
  m <- regmatches(txt, gregexpr("\"[^\"\n]*\"", txt))[[1]]
  gsub("^\"|\"$", "", m)
}
stem_of <- function(x) sub("_([0-9]+)$", "", x)
is_block <- function(x) grepl("_([0-9]+)$", x) & stem_of(x) != x
used <- list()
for (f in script_files) {
  s <- unique(if (grepl("\\.py$", f)) py_strings(f) else
    r_strings(parse(f, keep.source = FALSE, encoding = "UTF-8")))
  hit <- cols %in% s | (is_block(cols) & (stem_of(cols) %in% s | paste0(stem_of(cols), "_") %in% s))
  if (any(hit)) used[[f]] <- data.frame(column = cols[hit], file = basename(f))
}
used <- do.call(rbind, used)
used$key <- ifelse(is_block(used$column), stem_of(used$column), used$column)
keys <- unique(used$key[order(match(used$column, cols))])

# ---- 2. English labels ----------------------------------------------------------------
frozen <- function(file, name) {
  ex <- parse(file.path(proj, "analysis", file), keep.source = FALSE, encoding = "UTF-8")
  for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(name)))
    return(eval(e[[3]], baseenv()))
  stop("Frozen vector not found: ", name, " in ", file)
}
code_en <- list(種類 = frozen("derive_cohort.R", "shurui_en"),
                発生場面 = frozen("derive_cohort.R", "basho_en"),
                概要 = frozen("derive_cohort.R", "gaiyo_en"),
                事例の内容 = frozen("naiyo_top6.R", "NAIYO_EN"))
vuln_en <- frozen("derive_cohort.R", "vuln_en")
lab <- read.csv(file.path(root, "tools", "variable_labels_en.csv"), colClasses = "character",
                fileEncoding = "UTF-8", na.strings = character(0))
unknown <- read.csv(file.path(root, "shared", "unknown_code_map.csv"), colClasses = "character",
                    fileEncoding = "UTF-8-BOM", check.names = FALSE)
unknown$key <- ifelse(is_block(unknown[["変数名"]]), stem_of(unknown[["変数名"]]), unknown[["変数名"]])
bunrui <- read.csv(bunrui_path, colClasses = "character", fileEncoding = "UTF-8-BOM", check.names = FALSE)

type_of <- function(t) {
  if (is.na(t)) return("")
  if (grepl("二値フラグ", t)) return("flag")
  if (grepl("^数値|^区分\\(数値\\)", t)) return("numeric")
  if (grepl("キー", t)) return("key")
  if (grepl("テキスト", t)) return("text (summary label; used as present/absent)")
  "code"
}
parse_codes <- function(s) {
  if (is.na(s)) return(data.frame(code = character(), label_ja = character()))
  m <- regmatches(s, gregexpr("([0-9]+)\\s*=\\s*([^,，…]+)", s))[[1]]
  data.frame(code = sub("^([0-9]+)\\s*=.*$", "\\1", m),
             label_ja = trimws(sub("^[0-9]+\\s*=\\s*", "", m)))
}

rows <- list()
for (k in keys) {
  members <- used$column[used$key == k]
  first <- members[1]
  r <- dic[dic[["変数名（実列名）"]] == first, ]
  shown <- if (is_block(first)) paste0(k, "_1 ... ", k, "_10") else k
  ty <- type_of(r[["型"]])
  name_en <- lab$label_en[lab$column == k & lab$code == ""]
  if (!length(name_en) && k %in% names(vuln_en))
    name_en <- paste0("Patient condition before the event: ", gsub("_", " ", vuln_en[[k]]))
  if (!length(name_en)) stop("No English name for column: ", k)
  codes <- if (k %in% bunrui[["変数"]]) {
    b <- bunrui[bunrui[["変数"]] == k, ]
    data.frame(code = b[["コード"]], label_ja = b[["ラベル"]])
  } else parse_codes(r[["カテゴリ / コード"]])
  extra <- lab[lab$column == k & lab$code != "", ]
  for (i in seq_len(nrow(extra))) {
    j <- match(extra$code[i], codes$code)
    ja <- if (nzchar(extra$label_ja[i])) extra$label_ja[i] else if (!is.na(j)) codes$label_ja[j] else ""
    if (is.na(j)) codes <- rbind(codes, data.frame(code = extra$code[i], label_ja = ja))
    else codes$label_ja[j] <- ja
  }
  codes <- codes[order(suppressWarnings(as.numeric(codes$code))), , drop = FALSE]
  codes$label_en <- vapply(seq_len(nrow(codes)), function(i) {
    cd <- codes$code[i]
    if (!is.null(code_en[[k]])) return(unname(code_en[[k]][cd]) %||% "")
    e <- lab$label_en[lab$column == k & lab$code == cd]
    if (length(e)) return(e)
    if (ty == "flag" && cd == "1") return("Yes")
    ""
  }, "")
  if (nrow(codes) && any(!nzchar(codes$label_en) | is.na(codes$label_en)))
    stop("Missing English label for ", k, " code(s): ",
         paste(codes$code[!nzchar(codes$label_en) | is.na(codes$label_en)], collapse = ", "))
  u <- unknown[unknown$key == k, ]
  unk <- if (nrow(u)) paste(unique(ifelse(u[["ルール"]] == ">", paste0("> ", u[["不明コード"]]), u[["不明コード"]])), collapse = "; ") else ""
  used_in <- paste(sort(unique(used$file[used$key == k])), collapse = "; ")
  base <- data.frame(column = shown, column_en = name_en, type = ty,
                     definition_ja = sub("（当事者1人目）$", "", r[["定義"]]),
                     unknown_code_set_to_NA = unk, used_in = used_in)
  if (!nrow(codes)) codes <- data.frame(code = "", label_ja = "", label_en = "")
  rows[[k]] <- cbind(base[rep(1, nrow(codes)), ], codes, row.names = NULL)
}
out <- do.call(rbind, rows)
out <- out[, c("column", "column_en", "type", "definition_ja", "code", "label_ja", "label_en",
               "unknown_code_set_to_NA", "used_in")]

dir.create(file.path(root, "docs"), showWarnings = FALSE)
csv_path <- file.path(root, "docs", "variable_definitions.csv")
write.csv(out, csv_path, row.names = FALSE, fileEncoding = "UTF-8", na = "")

# ---- 3. Markdown: one summary table, then the code list of each coded column ----------
esc <- function(x) gsub("|", "\\|", x, fixed = TRUE)
summary_rows <- out[!duplicated(out$column), ]
md <- c("# Variable definitions",
        "",
        "Columns of the r19 data that the analysis scripts read. Generated by",
        "`tools/make_variable_definitions.R`; the same content, one row per code, is in",
        "`variable_definitions.csv`. Column names, codes and Japanese labels are as they",
        "appear in the data. \"Set to NA\" lists the codes that `shared/clean_unknown_codes.R`",
        "turns into missing values before analysis.",
        "",
        "| Column | English name | Type | Codes | Set to NA | Used in |",
        "|---|---|---|---|---|---|")
for (i in seq_len(nrow(summary_rows))) {
  s <- summary_rows[i, ]
  n_codes <- sum(out$column == s$column & nzchar(out$code))
  md <- c(md, sprintf("| %s | %s | %s | %s | %s | %s |", esc(s$column), esc(s$column_en), s$type,
                      if (n_codes) n_codes else "", s$unknown_code_set_to_NA, esc(s$used_in)))
}
for (k in unique(out$column)) {
  x <- out[out$column == k & nzchar(out$code), ]
  if (!nrow(x) || x$type[1] == "flag") next   # flags are 1 = applies, blank = does not
  md <- c(md, "", paste0("## ", k, " (", x$column_en[1], ")"), "",
          "| Code | Label (Japanese) | Label (English) |", "|---|---|---|",
          sprintf("| %s | %s | %s |", x$code, esc(x$label_ja), esc(x$label_en)))
}
md_path <- file.path(root, "docs", "variable_definitions.md")
con <- file(md_path, "wb"); writeBin(charToRaw(enc2utf8(paste0(md, "\n", collapse = ""))), con); close(con)
message("Wrote ", nrow(summary_rows), " columns (", nrow(out), " rows) to ", csv_path, " and ", md_path)
