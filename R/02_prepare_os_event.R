# 조은 1주차 2번: 사망 1, 중도절단 0, 결측·미확인 NA.
# 저장소 최상위 폴더에서 실행: Rscript R/02_prepare_os_event.R

parse_os_status <- function(x) {
  raw <- as.character(x)
  status <- trimws(raw)
  missing <- is.na(status) | status %in% c("", "NA")
  known <- !missing & status %in% c("1:DECEASED", "0:LIVING")
  unknown <- !missing & !known
  event <- rep(NA_integer_, length(status))
  event[which(status == "1:DECEASED")] <- 1L
  event[which(status == "0:LIVING")] <- 0L
  list(event = event, missing = missing, unknown = unknown, raw = raw)
}

prepare_os_event <- function(metabric, output_dir = ".") {
  required <- c("Patient ID", "Overall Survival Status", "time_months")
  if (!all(required %in% names(metabric))) {
    stop("필수 열이 없습니다. 먼저 01_prepare_os_time.R을 실행하세요.")
  }
  parsed <- parse_os_status(metabric[["Overall Survival Status"]])
  metabric$event <- parsed$event
  event <- metabric$event
  stopifnot(
    is.integer(event), length(event) == nrow(metabric),
    all(is.na(event) | event %in% c(0L, 1L)),
    all(is.na(event[parsed$missing | parsed$unknown]))
  )

  summary_table <- data.frame(
    metric = c("total_rows", "deceased_event_1", "living_censored_0",
               "original_status_missing", "unknown_status", "event_na",
               "time_and_event_available", "positive_time_and_event_available"),
    value = c(nrow(metabric), sum(event == 1L, na.rm = TRUE),
              sum(event == 0L, na.rm = TRUE), sum(parsed$missing),
              sum(parsed$unknown), sum(is.na(event)),
              sum(!is.na(metabric$time_months) & !is.na(event)),
              sum(metabric$time_months > 0 & !is.na(event), na.rm = TRUE))
  )
  status_label <- parsed$raw
  status_label[parsed$missing] <- "<MISSING>"
  event_label <- ifelse(is.na(event), "NA", as.character(event))
  crosscheck <- as.data.frame(table(original_status = status_label,
                                    event = event_label), stringsAsFactors = FALSE)
  crosscheck <- crosscheck[crosscheck$Freq > 0, , drop = FALSE]
  flagged <- which(parsed$missing | parsed$unknown)
  issues <- data.frame(
    row_in_data = flagged,
    patient_id = metabric[["Patient ID"]][flagged],
    original_status = parsed$raw[flagged],
    event = event[flagged],
    reason = ifelse(parsed$missing[flagged], "original_missing", "unknown_status")
  )

  results_dir <- file.path(output_dir, "results", "week1")
  processed_dir <- file.path(output_dir, "data", "processed")
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
  for (name in c("os_event_summary", "os_event_crosscheck", "os_event_issues")) {
    value <- switch(name, os_event_summary = summary_table,
                    os_event_crosscheck = crosscheck, os_event_issues = issues)
    write.csv(value, file.path(results_dir, paste0(name, ".csv")),
              row.names = FALSE, na = "", fileEncoding = "UTF-8")
  }
  saveRDS(metabric, file.path(processed_dir, "metabric_os_time_event.rds"))
  print(summary_table, row.names = FALSE)
  print(crosscheck, row.names = FALSE)
  if (any(parsed$unknown)) {
    warning("미확인 상태는 event=NA로 유지했습니다. os_event_issues.csv를 확인하세요.")
  }
  # 이 단계에서는 시간 0·결측 행을 제외하거나 림프절 집단을 생성하지 않는다.
  invisible(metabric)
}

source("R/01_prepare_os_time.R")
metabric <- prepare_os_event(metabric)
