# 조은 1주차: 양성 림프절 개수 집단과 기본 분석 대상 선정.
# 저장소 최상위 폴더에서 Rscript R/03_prepare_nodes_and_eligibility.R

parse_positive_nodes <- function(x) {
  raw <- as.character(x)
  trimmed <- trimws(raw)
  missing <- is.na(trimmed) | trimmed %in% c("", "NA")
  trimmed[missing] <- NA_character_
  nodes <- suppressWarnings(as.numeric(trimmed))
  invalid <- !missing & (is.na(nodes) | !is.finite(nodes) | nodes < 0 | nodes != floor(nodes))
  nodes[invalid] <- NA_real_
  group <- cut(nodes, breaks = c(-Inf, 0, 3, 9, Inf),
               labels = c("0", "1-3", "4-9", "10+"), right = TRUE)
  list(nodes = nodes, group = group, missing = missing, invalid = invalid)
}

prepare_nodes_and_eligibility <- function(metabric, output_dir = ".") {
  required <- c("Patient ID", "Lymph nodes examined positive", "time_months", "event")
  if (!all(required %in% names(metabric))) stop("먼저 시간·사건 전처리를 실행하세요.")
  parsed <- parse_positive_nodes(metabric[["Lymph nodes examined positive"]])
  metabric$nodes_positive <- parsed$nodes
  # 양성 림프절 '개수 집단'이며 N0~N3 병기가 아니다. 0개가 기준 수준이다.
  metabric$node_group <- parsed$group
  time <- metabric$time_months
  event <- metabric$event
  time_valid <- !is.na(time) & is.finite(time) & time > 0
  event_valid <- !is.na(event) & event %in% c(0L, 1L)
  nodes_valid <- !is.na(metabric$node_group)

  # 원본 행은 유지하고 분석 가능 여부 및 최초 제외 사유를 별도 열로 기록한다.
  reason <- rep(NA_character_, nrow(metabric))
  reason[is.na(time)] <- "time_missing_or_invalid"
  reason[is.na(reason) & !is.finite(time)] <- "time_nonfinite"
  reason[is.na(reason) & !is.na(time) & time < 0] <- "time_negative"
  reason[is.na(reason) & !is.na(time) & time == 0] <- "time_zero"
  reason[is.na(reason) & !event_valid] <- "event_missing_or_unknown"
  reason[is.na(reason) & parsed$missing] <- "nodes_missing"
  reason[is.na(reason) & parsed$invalid] <- "nodes_invalid"
  metabric$exclusion_reason <- reason
  metabric$eligible_basic <- time_valid & event_valid & nodes_valid
  stopifnot(identical(metabric$eligible_basic, is.na(reason)))
  analysis_basic <- metabric[metabric$eligible_basic, , drop = FALSE]

  count_groups <- function(data) {
    do.call(rbind, lapply(levels(metabric$node_group), function(g) {
      idx <- which(data$node_group == g)
      data.frame(node_group = g, n = length(idx),
                 deceased = sum(data$event[idx] == 1L, na.rm = TRUE),
                 censored = sum(data$event[idx] == 0L, na.rm = TRUE),
                 event_na = sum(is.na(data$event[idx])))
    }))
  }
  all_groups <- count_groups(metabric)
  basic_groups <- count_groups(analysis_basic)
  flow <- data.frame(
    stage = c("original", "time_missing_or_invalid", "time_negative", "time_zero",
              "event_missing_or_unknown", "nodes_missing", "nodes_invalid", "eligible_basic"),
    excluded_this_step = c(0L, sum(reason == "time_missing_or_invalid", na.rm = TRUE) +
                            sum(reason == "time_nonfinite", na.rm = TRUE),
                          sum(reason == "time_negative", na.rm = TRUE),
                          sum(reason == "time_zero", na.rm = TRUE),
                          sum(reason == "event_missing_or_unknown", na.rm = TRUE),
                          sum(reason == "nodes_missing", na.rm = TRUE),
                          sum(reason == "nodes_invalid", na.rm = TRUE), 0L)
  )
  flow$remaining <- nrow(metabric) - cumsum(flow$excluded_this_step)
  audit <- data.frame(
    metric = c("time_missing", "time_negative", "time_zero", "time_nonfinite",
               "event_missing_or_unknown", "nodes_missing_all", "nodes_invalid_all"),
    n = c(sum(is.na(time)), sum(time < 0, na.rm = TRUE), sum(time == 0, na.rm = TRUE),
          sum(!is.na(time) & !is.finite(time)), sum(!event_valid),
          sum(parsed$missing), sum(parsed$invalid))
  )
  stopifnot(nrow(metabric) == sum(!metabric$eligible_basic) + nrow(analysis_basic),
            sum(basic_groups$n) == nrow(analysis_basic),
            all(basic_groups$n == basic_groups$deceased + basic_groups$censored),
            tail(flow$remaining, 1) == nrow(analysis_basic))
  # audit의 사유별 수는 겹칠 수 있으므로 합산하지 않는다. flow는 최초 사유로만 집계한다.
  results_dir <- file.path(output_dir, "results", "week1")
  processed_dir <- file.path(output_dir, "data", "processed")
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
  tables <- list(node_groups_all = all_groups, node_groups_basic = basic_groups,
                 eligibility_flow = flow, eligibility_audit = audit)
  for (name in names(tables)) {
    write.csv(tables[[name]], file.path(results_dir, paste0(name, ".csv")),
              row.names = FALSE, na = "", fileEncoding = "UTF-8")
  }
  write.csv(metabric[!metabric$eligible_basic,
                    c("Patient ID", "time_months", "event", "nodes_positive", "exclusion_reason")],
            file.path(results_dir, "eligibility_issues.csv"), row.names = FALSE, na = "",
            fileEncoding = "UTF-8")
  saveRDS(metabric, file.path(processed_dir, "metabric_all_flagged.rds"))
  saveRDS(analysis_basic, file.path(processed_dir, "metabric_basic_eligible.rds"))
  print(flow, row.names = FALSE)
  print(basic_groups, row.names = FALSE)
  # 기본 적격 자료일 뿐 보정변수 결측까지 반영한 최종 공통 분석 표본은 아니다.
  invisible(list(all = metabric, basic = analysis_basic))
}

source("R/02_prepare_os_event.R")
prepared <- prepare_nodes_and_eligibility(metabric)
metabric <- prepared$all
analysis_basic <- prepared$basic
