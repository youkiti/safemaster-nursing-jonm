# Normalize numeric unknown codes to NA in the r19 data.
#
# Extract only codes explicitly defined as "<number>=unknown" in the dictionary's
# category/code column. Restrict recoding to these definitions so valid values
# such as 9 years, 9 months, or 9 hours are not incorrectly treated as missing.
# Add empirically identified weekly-hours sentinels (999 and values above 168)
# explicitly. Shift-system unknown codes require the separate classification
# table and cannot be established from this dictionary, so they are excluded.
#
# Run from the repository root:
#   Rscript shared/clean_unknown_codes.R --dry-run   # Show mapping and counts without applying replacements
#   Rscript shared/clean_unknown_codes.R             # Back up the raw RDS to _raw, then overwrite with cleaned data

suppressPackageStartupMessages({ library(readxl); library(dplyr) })

DRY    <- "--dry-run" %in% commandArgs(trailingOnly = TRUE)
DICT   <- Sys.getenv("SAFEMASTER_DICT")
RDS    <- "data/safemaster_r19_text.rds"
RAW    <- "data/safemaster_r19_text_raw.rds"
MAPCSV <- "shared/unknown_code_map.csv"
LOGMD  <- "shared/unknown_code_clean_log.md"

stopifnot(file.exists(DICT), file.exists(RDS))

# Extract dictionary entries of the form "<number>=unknown".
dic <- suppressMessages(read_excel(DICT, sheet = "変数辞書", col_types = "text"))
nm  <- dic[["変数名（実列名）"]]; cd <- dic[["カテゴリ / コード"]]
map <- list()
for (i in seq_len(nrow(dic))) {
  if (is.na(cd[i])) next
  m <- regmatches(cd[i], gregexpr("([0-9]+)\\s*=\\s*不明", cd[i]))[[1]]
  if (length(m) == 0) next
  for (tok in m) {
    code <- sub(".*?([0-9]+)\\s*=\\s*不明.*", "\\1", tok)
    map[[length(map) + 1]] <- data.frame(変数名 = nm[i], 不明コード = code,
      ルール = "==", 出所 = "辞書", 辞書コード定義 = cd[i], stringsAsFactors = FALSE)
  }
}
map <- bind_rows(map)

# Add empirical weekly-hours sentinels not documented in the dictionary.
work_cols <- grep("^直前１週間の勤務時間_[0-9]+$", nm, value = TRUE)
emp <- data.frame(変数名 = work_cols, 不明コード = "168", ルール = ">",
  出所 = "実データ検証", 辞書コード定義 = "0〜（時間）; 999=不明・週168h超は異常値（辞書外）",
  stringsAsFactors = FALSE)
map <- bind_rows(map, emp) %>% arrange(変数名)

# Read the RDS.
d <- readRDS(RDS)
names(d) <- make.unique(names(d))
# Normalize raw blanks and "." to NA before testing replacement rules.
norm_na <- function(v) { v[v == "." | v == ""] <- NA; v }

target_cols <- function(name) {
  idx <- which(names(d) == name)
  if (length(idx) == 0) idx <- which(startsWith(names(d), paste0(name, "...")))
  idx
}
num <- function(v) suppressWarnings(as.numeric(v))

# Apply replacements and record counts.
map$対象列数 <- 0L; map$NA化件数 <- 0L; map$該当列 <- ""
for (i in seq_len(nrow(map))) {
  idx <- target_cols(map$変数名[i]); map$対象列数[i] <- length(idx)
  if (length(idx) == 0) next
  map$該当列[i] <- paste(names(d)[idx], collapse = ";")
  hit_total <- 0L
  for (j in idx) {
    v <- norm_na(d[[j]]); x <- num(v)
    hit <- if (map$ルール[i] == ">") !is.na(x) & x >  as.numeric(map$不明コード[i])
           else                       !is.na(x) & x == as.numeric(map$不明コード[i])
    hit_total <- hit_total + sum(hit)
    if (!DRY) { v[hit] <- NA; d[[j]] <- v }
  }
  map$NA化件数[i] <- hit_total
}

# Compare before/after counts in an illustrative analysis cohort.
cohort_summary <- function(dat) {
  names(dat) <- make.unique(names(dat))
  cf <- function(name){i<-which(names(dat)==name|startsWith(names(dat),paste0(name,"...")));if(length(i)==0)return(rep(NA,nrow(dat)));norm_na(dat[[i[1]]])}
  kanja<-num(cf("患者区分")); age<-num(cf("患者の年齢")); gaiyo<-num(cf("概要"))
  jiko<-num(cf("事故の程度")); chiryo<-num(cf("治療の程度"))
  co <- (!is.na(kanja)&kanja==2)&(age%in%c(1,2))&(!is.na(gaiyo)&gaiyo!=5); co[is.na(co)]<-FALSE
  ona <- co & is.na(jiko) & is.na(chiryo)
  sev <- co & !ona & ((!is.na(jiko)&jiko==1) | (jiko%in%c(1,2,3) & !is.na(chiryo) & chiryo==3))
  c("Cohort"=sum(co), "Missing outcome"=sum(ona,na.rm=TRUE),
    "Main analysis"=sum(co&!ona,na.rm=TRUE), "Severe"=sum(sev,na.rm=TRUE),
    "Death"=sum(co & !is.na(jiko) & jiko==1,na.rm=TRUE))
}
d_raw <- readRDS(RDS)
before <- cohort_summary(d_raw)
after  <- if (DRY) {
  d_after <- d_raw; names(d_after) <- make.unique(names(d_after))
  for (i in seq_len(nrow(map))) { idx<-target_cols(map$変数名[i]); for(j in idx){v<-norm_na(d_after[[j]]);x<-num(v);hit<-if(map$ルール[i]==">")!is.na(x)&x>as.numeric(map$不明コード[i]) else !is.na(x)&x==as.numeric(map$不明コード[i]);v[hit]<-NA;d_after[[j]]<-v} }
  cohort_summary(d_after)
} else cohort_summary(d)

# Export the mapping CSV and summarize the impact.
dir.create("shared", showWarnings = FALSE)
tmp <- tempfile(fileext=".csv"); write.csv(map, tmp, row.names=FALSE, fileEncoding="UTF-8")
con<-file(MAPCSV,"wb"); writeBin(as.raw(c(0xEF,0xBB,0xBF)),con); writeBin(readBin(tmp,"raw",file.size(tmp)),con); close(con); unlink(tmp)

cat("=== Unknown-code mapping (", nrow(map), " rows)", if(DRY)"[DRY-RUN]" else "[APPLIED]", "===\n")
print(map[,c("変数名","不明コード","ルール","出所","対象列数","NA化件数")], row.names=FALSE)
cat("\nMapping CSV: ", MAPCSV, "\n")
cat("\n=== Before-to-after impact on the example cohort ===\n")
imp <- data.frame("Metric"=names(before), before=as.integer(before), after=as.integer(after),
                  "Difference"=as.integer(after)-as.integer(before))
print(imp, row.names=FALSE)

# When applying changes: back up, overwrite, and log.
if (!DRY) {
  if (!file.exists(RAW)) file.copy(RDS, RAW) else message("RAW backup already exists: ", RAW)
  saveRDS(d, RDS)
  lg<-file(LOGMD,"w",encoding="UTF-8"); wl<-function(...)writeLines(c(...),lg)
  wl("# Unknown-code cleaning log","", paste0("Generated: ", format(Sys.time())),
     paste0("Backup: ", RAW, " / Overwritten: ", RDS),"",
     "| Variable | Unknown code | Rule | Source | Converted to NA |","|---|---|---|---|---|")
  for(i in seq_len(nrow(map))) wl(sprintf("| %s | %s | %s | %s | %d |",
     map$変数名[i],map$不明コード[i],map$ルール[i],map$出所[i],map$NA化件数[i]))
  wl("", "## Cohort impact", "| Metric | before | after | Difference |","|---|---|---|---|")
  for(k in seq_len(nrow(imp))) wl(sprintf("| %s | %d | %d | %+d |",imp$Metric[k],imp$before[k],imp$after[k],imp$Difference[k]))
  close(lg); message("Log: ", LOGMD); message("done: cleaned ", RDS)
} else message("[DRY-RUN] No data changes written. Rerun without --dry-run to apply.")
