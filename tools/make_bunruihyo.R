# Extract the code-label lists for three classification variables (種類, 発生場面,
# 事例の内容) from the "分類表" (classification table) sheet of the r19 master workbook,
# and write them to projects/nursing_incidents/output/bunruihyo_種類_発生場面_事例の内容.csv,
# which derive_cohort.R, naiyo_top6.R and jonm_r1_common.R read.
#
# Usage (from the repository root):
#   SAFEMASTER_XLSX=/path/to/r19_master.xlsx Rscript tools/make_bunruihyo.R
#
# Layout of the sheet: column 1 names the variable on the first row of each block and is
# blank on the rows below it, column 2 holds the label and column 3 the code.

suppressPackageStartupMessages(library(readxl))

xlsx <- Sys.getenv("SAFEMASTER_XLSX")
if (!nzchar(xlsx) || !file.exists(xlsx))
  stop("Set SAFEMASTER_XLSX to the path of the r19 master workbook.")
root <- normalizePath(".")
while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root)
  root <- dirname(root)
out <- file.path(root, "projects", "nursing_incidents", "output",
                 "bunruihyo_種類_発生場面_事例の内容.csv")

x <- as.data.frame(read_excel(xlsx, sheet = "分類表", col_names = FALSE,
                              col_types = "text", .name_repair = "minimal"))
var <- x[[1]]
for (i in seq_along(var)[-1]) if (is.na(var[i])) var[i] <- var[i - 1]
vars <- c("種類", "発生場面", "事例の内容")
keep <- var %in% vars & !is.na(x[[3]]) & x[[3]] != "."
tab <- data.frame(変数 = var[keep], コード = x[[3]][keep], ラベル = x[[2]][keep])
tab <- tab[order(match(tab$変数, vars), as.numeric(tab$コード)), ]
# Stop before writing anything if a block is incomplete or a label would need CSV quoting
# (the readers expect plain comma-separated fields).
expected <- c(種類 = 137L, 発生場面 = 54L, 事例の内容 = 156L)   # r19 code sets 1..n
for (v in vars) {
  codes <- suppressWarnings(as.integer(tab$コード[tab$変数 == v]))
  if (!identical(sort(codes), seq_len(expected[[v]])))
    stop("Codes of ", v, " are not exactly 1..", expected[[v]], " in the 分類表 sheet.")
}
if (anyNA(tab$ラベル) || any(!nzchar(trimws(tab$ラベル))))
  stop("Some codes have no label in the 分類表 sheet.")
if (any(grepl("[,\"\r\n]", tab$ラベル)))
  stop("A label contains a comma, quote or line break; this CSV is written unquoted.")

dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
con <- file(out, "wb")
writeBin(c(as.raw(c(0xEF, 0xBB, 0xBF)),
           charToRaw(enc2utf8(paste0(c("変数,コード,ラベル",
                                       paste(tab$変数, tab$コード, tab$ラベル, sep = ",")),
                                     "\r\n", collapse = "")))), con)
close(con)
message("Wrote ", nrow(tab), " rows to ", out, " (",
        paste(sprintf("%s %d", vars, as.integer(table(factor(tab$変数, vars)))), collapse = ", "), ")")
