# Build the all-text cache data/safemaster_r19_text.rds from the r19 master workbook.
#
# Every column is read as text: numeric code columns contain the missing-value marker "."
# and type guessing would silently turn such cells into NA.
# Run shared/clean_unknown_codes.R afterwards; it sets the dictionary's "unknown" codes
# to NA in this file (keeping the untouched copy as data/safemaster_r19_text_raw.rds).
#
# Usage (from the repository root):
#   SAFEMASTER_XLSX=/path/to/r19_master.xlsx Rscript tools/build_r19_text_rds.R

xlsx <- Sys.getenv("SAFEMASTER_XLSX")
if (!nzchar(xlsx) || !file.exists(xlsx))
  stop("Set SAFEMASTER_XLSX to the path of the r19 master workbook.")
root <- normalizePath(".")
while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root)
  root <- dirname(root)
cache <- file.path(root, "data", "safemaster_r19_text.rds")
if (file.exists(cache)) stop("Already exists, remove it first: ", cache)

message("Reading the master workbook with every column as text (this takes a while)...")
d <- readxl::read_excel(xlsx, sheet = "全データまとめ", col_types = "text")
d <- as.data.frame(d)
dir.create(dirname(cache), recursive = TRUE, showWarnings = FALSE)
saveRDS(d, cache)
message("Wrote ", nrow(d), " rows x ", ncol(d), " columns to ", cache)
