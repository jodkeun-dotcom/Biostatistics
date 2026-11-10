# 조은 1주차 1번: 전체생존 관측시간을 숫자형(개월)으로 정리한다.
# 저장소 최상위 폴더에서 실행: Rscript R/01_prepare_os_time.R
# source("R/01_prepare_os_time.R")로 실행하면 metabric 객체도 사용할 수 있다.

parse_os_months <- function(x) {
  raw <- as.character(x)
  trimmed <- trimws(raw)
  missing <- is.na(trimmed) | trimmed %in% c("", "NA")
  trimmed[missing] <- NA_character_
  numeric_time <- suppressWarnings(as.numeric(trimmed))
  invalid <- !missing & (is.na(numeric_time) | !is.finite(numeric_time))
  numeric_time[invalid] <- NA_real_
  list(time = numeric_time, missing = missing, invalid = invalid, raw = raw)
}

prepare_os_time <- function(input_path, output_dir = ".") {
  # 원본 문자열을 보존하여 숫자 변환 과정에서 누락되는 값이 있는지 확인한다.
  metabric <- read.delim(
    input_path, sep = "\t", header = TRUE, check.names = FALSE,
    colClasses = "character", stringsAsFactors = FALSE,
    na.strings = c("", "NA")
  )
  required <- c("Patient ID", "Overall Survival (Months)")
  if (!all(required %in% names(metabric))) {
    stop("필수 열이 없습니다: ", paste(setdiff(required, names(metabric)), collapse = ", "))
  }

  parsed <- parse_os_months(metabric[["Overall Survival (Months)"]])
  metabric$time_months <- parsed$time
  time <- metabric$time_months
  positive <- !is.na(time) & time > 0
  zero <- !is.na(time) & time == 0
  negative <- !is.na(time) & time < 0
  stopifnot(
    is.double(time), length(time) == nrow(metabric),
    sum(parsed$missing) + sum(parsed$invalid) + sum(!is.na(time)) == nrow(metabric)
  )

  valid <- time[!is.na(time)]
  summary_table <- data.frame(
    metric = c("total_rows", "original_missing", "invalid_numeric",
               "numeric_nonmissing", "positive_time", "zero_time", "negative_time",
               "minimum_months", "maximum_months"),
    value = c(nrow(metabric), sum(parsed$missing), sum(parsed$invalid),
              length(valid), sum(positive), sum(zero), sum(negative),
              if (length(valid)) min(valid) else NA_real_,
              if (length(valid)) max(valid) else NA_real_)
  )

  reason <- rep(NA_character_, nrow(metabric))
  reason[parsed$missing] <- "original_missing"
  reason[parsed$invalid] <- "invalid_numeric"
  reason[zero] <- "zero_time_pending_team_decision"
  reason[negative] <- "negative_time_pending_review"
  issue_rows <- which(!is.na(reason))
  issues <- data.frame(
    row_in_data = issue_rows,
    patient_id = metabric[["Patient ID"]][issue_rows],
    original_os_months = parsed$raw[issue_rows],
    time_months = time[issue_rows],
    reason = reason[issue_rows]
  )

  results_dir <- file.path(output_dir, "results", "week1")
  processed_dir <- file.path(output_dir, "data", "processed")
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(summary_table, file.path(results_dir, "os_time_summary.csv"),
            row.names = FALSE, na = "", fileEncoding = "UTF-8")
  write.csv(issues, file.path(results_dir, "os_time_issues.csv"),
            row.names = FALSE, na = "", fileEncoding = "UTF-8")
  print(summary_table, row.names = FALSE)

  # 0·음수·결측 기록의 제외 여부는 별도로 결정한다. 모든 행과 원본 열을 보존한다.
  # 사건(event) 코딩과 림프절 집단 생성은 다음 작업에서 수행한다.
  if (any(parsed$invalid)) {
    stop("숫자로 변환할 수 없는 시간이 있습니다. os_time_issues.csv를 확인하세요.")
  }
  saveRDS(metabric, file.path(processed_dir, "metabric_os_time.rds"))
  invisible(metabric)
}

metabric <- prepare_os_time("data/raw/brca_metabric_clinical_data.tsv")
