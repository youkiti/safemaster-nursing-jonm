# shared/safe_cols.R — column access with explicit missing-column diagnostics
#
# Route named column access through these helpers so an absent column cannot
# silently become all NA. Missing columns warn by default and stop in strict mode.
#
# Usage:
#   source("shared/safe_cols.R")
#   orm  <- flag(d, "手術室")                 # Code "1" is TRUE; absent column warns and returns FALSE
#   occ  <- col_first(d, "当事者職種_1")       # Raw values; absent column warns and returns NA
#   outp <- flag_outpatient(d)                # OR four outpatient flags, including emergency care
#   assert_cols(d, c("手術室","分娩室","外来処置室"))  # Check all named columns up front
#
# options(safemaster.strict_cols = TRUE) turns missing-column warnings into errors.
# Duplicate names have a "name...N" suffix after make.unique; use the first code column.
.sm_match_idx <- function(have, name) {
  which(have == name | startsWith(have, paste0(name, "...")))
}

# Return character column values; if absent, warn (stop in strict mode) and return all NA.
col_first <- function(d, name, .strict = getOption("safemaster.strict_cols", FALSE)) {
  idx <- .sm_match_idx(names(d), name)
  if (length(idx) == 0) {
    msg <- sprintf("[safe_cols] Column not found: '%s'; returning all NA (prevents silent missing-column NAs)", name)
    if (isTRUE(.strict)) stop(msg, call. = FALSE) else warning(msg, call. = FALSE)
    return(rep(NA_character_, nrow(d)))
  }
  d[[idx[1]]]
}

# One-hot flag: "1" is TRUE; other/missing values are FALSE. Absent columns warn (stop in strict mode) and return all FALSE.
# For compatibility, accept a vector directly when name is omitted.
flag <- function(d, name, .strict = getOption("safemaster.strict_cols", FALSE)) {
  if (missing(name)) {            # Vector-only signature: flag(<vector>)
    col <- d
    return(!is.na(col) & col == "1")
  }
  col <- col_first(d, name, .strict = .strict)
  !is.na(col) & col == "1"
}

# No aggregate outpatient location column exists; combine the individual flags by OR.
# Include emergency care by default; set include_er=FALSE to exclude it.
# flag() checks each column so renamed or absent columns produce diagnostics.
flag_outpatient <- function(d, include_er = TRUE, .strict = getOption("safemaster.strict_cols", FALSE)) {
  cols <- c("外来処置室", "外来診察室", "外来待合室")
  if (isTRUE(include_er)) cols <- c(cols, "救急外来")
  Reduce(`|`, lapply(cols, function(cn) flag(d, cn, .strict = .strict)))
}

# Validate all named columns up front and stop if any are absent.
assert_cols <- function(d, cols) {
  have <- names(d)
  miss <- cols[!vapply(cols, function(n) length(.sm_match_idx(have, n)) > 0, logical(1))]
  if (length(miss)) {
    stop(sprintf("[safe_cols] Required columns are missing: %s", paste(miss, collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}
