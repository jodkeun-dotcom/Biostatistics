# 영아 PR #5의 품질 확인 + 세은 PR #4의 변수 코딩 + 조은 PR #6의 시간·사건·림프절.
# 실행: 저장소 최상위 폴더에서 Rscript R/04_prepare_common.R

prepare_common <- function(metabric, output_dir = ".") {
  n <- nrow(metabric)
  ids <- metabric[["Patient ID"]]
  if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
    stop("Patient ID 결측·공백·중복을 먼저 확인하세요.")
  }
  derived <- c("age", "size_mm", "grade", "er", "pr", "her2",
               "chemo", "hormone", "menopause", "cohort")
  if (any(derived %in% names(metabric))) stop("보정변수 별칭이 이미 있습니다.")
  numeric_map <- c(age = "Age at Diagnosis", size_mm = "Tumor Size")
  factor_map <- c(grade = "Neoplasm Histologic Grade", er = "ER Status",
                  pr = "PR Status", her2 = "HER2 Status", chemo = "Chemotherapy",
                  hormone = "Hormone Therapy", menopause = "Inferred Menopausal State",
                  cohort = "Cohort")
  levels_map <- list(grade = as.character(1:3), er = c("Negative", "Positive"),
                     pr = c("Negative", "Positive"), her2 = c("Negative", "Positive"),
                     chemo = c("NO", "YES"), hormone = c("NO", "YES"),
                     menopause = c("Pre", "Post"), cohort = as.character(1:9))
  checks <- list()
  for (name in names(numeric_map)) {
    x <- trimws(metabric[[numeric_map[[name]]]])
    missing <- is.na(x) | x %in% c("", "NA")
    value <- suppressWarnings(as.numeric(x))
    bad <- !missing & (is.na(value) | !is.finite(value) | value <= 0)
    if (any(bad)) stop("숫자형 보정변수의 부적절한 값: ", name)
    value[missing] <- NA_real_
    metabric[[name]] <- value
    checks[[name]] <- data.frame(variable = name, source = numeric_map[[name]],
                                original_missing = sum(missing), new_na = 0L)
  }
  for (name in names(factor_map)) {
    x <- trimws(metabric[[factor_map[[name]]]])
    missing <- is.na(x) | x %in% c("", "NA")
    x[missing] <- NA_character_
    unknown <- !missing & !x %in% levels_map[[name]]
    if (any(unknown)) stop("범주 사전에 없는 값: ", name, " / ", paste(unique(x[unknown]), collapse = ", "))
    metabric[[name]] <- factor(x, levels = levels_map[[name]], ordered = FALSE)
    checks[[name]] <- data.frame(variable = name, source = factor_map[[name]],
                                original_missing = sum(missing), new_na = 0L)
  }
  metabric$patient_id <- ids
  core <- c("age", "size_mm", "grade", "er", "pr", "her2")
  therapy <- c("chemo", "hormone")
  has_os <- !is.na(metabric$time_months) & !is.na(metabric$event)
  core_complete <- complete.cases(metabric[core])
  therapy_complete <- complete.cases(metabric[therapy])
  metabric$eligible_adjusted <- metabric$eligible_basic & core_complete
  # 모형 1~3 비교용 공통 표본: 기본 보정변수와 치료 변수가 모두 있는 사람.
  metabric$eligible_common <- metabric$eligible_adjusted & therapy_complete
  reason <- metabric$exclusion_reason
  reason[is.na(reason) & !core_complete] <- "core_covariates_missing"
  reason[is.na(reason) & !therapy_complete] <- "treatment_covariates_missing"
  metabric$common_exclusion_reason <- reason
  stopifnot(identical(is.na(reason), metabric$eligible_common))
  analysis_common <- metabric[metabric$eligible_common, , drop = FALSE]

  masks <- list(original = rep(TRUE, n), survival_available = has_os,
                positive_time_and_event = has_os & metabric$time_months > 0,
                basic_time_event_nodes = metabric$eligible_basic,
                adjusted_core_complete = metabric$eligible_adjusted,
                common_including_treatment = metabric$eligible_common)
  availability <- data.frame(
    stage = names(masks), n = vapply(masks, sum, integer(1)),
    deceased = vapply(masks, function(k) sum(k & metabric$event == 1L, na.rm = TRUE), integer(1)),
    censored = vapply(masks, function(k) sum(k & metabric$event == 0L, na.rm = TRUE), integer(1))
  )
  availability$excluded_from_previous <- c(0L, -diff(availability$n))
  # 원본 단계에는 사건 미확인도 있으므로 원본 n = 사망+중도절단은 성립하지 않는다.
  groups <- do.call(rbind, lapply(levels(metabric$node_group), function(g) {
    x <- analysis_common[which(analysis_common$node_group == g), , drop = FALSE]
    data.frame(node_group = g, n = nrow(x), deceased = sum(x$event == 1L),
               censored = sum(x$event == 0L))
  }))
  missing <- do.call(rbind, lapply(derived, function(name) {
    data.frame(variable = name, missing_all = sum(is.na(metabric[[name]])),
               missing_basic = sum(is.na(metabric[[name]][metabric$eligible_basic])),
               missing_common = sum(is.na(analysis_common[[name]])))
  }))
  cohorts <- as.data.frame(table(cohort = metabric$cohort, has_os = has_os, useNA = "ifany"))
  menopause_valid <- complete.cases(metabric[c("age", "menopause")])
  menopause_mismatch <- sum((metabric$menopause[menopause_valid] == "Post") !=
                             (metabric$age[menopause_valid] >= 50))
  comparable_er <- complete.cases(metabric[c("ER Status", "ER status measured by IHC")])
  ihc <- as.character(metabric[["ER status measured by IHC"]])
  ihc[ihc == "Positve"] <- "Positive" # 비교용 복사본만 교정하며 원본 IHC 열은 보존.
  reconciliation <- data.frame(
    check = c("duplicate_patient_id", "survival_available", "core_complete_with_os",
              "nodes_and_core_with_os_before_time_filter", "common_n", "common_deceased",
              "menopause_vs_age50_mismatch", "ER_vs_IHC_disagreement"),
    observed = c(sum(duplicated(ids)), sum(has_os), sum(has_os & core_complete),
                 sum(has_os & !is.na(metabric$node_group) & core_complete),
                 nrow(analysis_common), sum(analysis_common$event == 1L),
                 menopause_mismatch, sum(metabric[["ER Status"]][comparable_er] != ihc[comparable_er])),
    expected_from_team_checks = c(0, 1981, 1875, 1815, 1815, 1041, 0, 128)
  )
  reconciliation$matches <- reconciliation$observed == reconciliation$expected_from_team_checks
  if (!all(reconciliation$matches)) stop("영아·세은의 확인값과 불일치합니다. 원본 버전 및 처리 기준을 확인하세요.")
  stopifnot(all(groups$n == groups$deceased + groups$censored),
            sum(groups$n) == nrow(analysis_common),
            all(analysis_common$time_months > 0),
            all(complete.cases(analysis_common[c(core, therapy)])))
  results_dir <- file.path(output_dir, "results", "week1")
  processed_dir <- file.path(output_dir, "data", "processed")
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
  tables <- list(common_availability = availability, common_groups = groups,
                 common_covariate_missing = missing, common_coding_checks = do.call(rbind, checks),
                 common_cohort_availability = cohorts, team_reconciliation = reconciliation)
  for (name in names(tables)) {
    write.csv(tables[[name]], file.path(results_dir, paste0(name, ".csv")),
              row.names = FALSE, na = "", fileEncoding = "UTF-8")
  }
  saveRDS(metabric, file.path(processed_dir, "metabric_common_all.rds"))
  saveRDS(analysis_common, file.path(processed_dir, "analysis_common.rds"))
  print(availability, row.names = FALSE)
  print(groups, row.names = FALSE)
  print(reconciliation, row.names = FALSE)
  invisible(list(all = metabric, common = analysis_common))
}

source("R/03_prepare_nodes_and_eligibility.R")
common_prepared <- prepare_common(metabric)
metabric <- common_prepared$all
analysis_common <- common_prepared$common
