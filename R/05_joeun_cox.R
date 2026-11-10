# 조은 2주차: 공통 표본의 Cox 모형·전체 및 변수별 가설검정.
# 저장소 최상위에서 Rscript R/05_joeun_cox.R
# survival 외 추가 패키지는 필요하지 않다. 실제 분석은 이 파일에서 시작한다.
suppressPackageStartupMessages(library(survival))
source("R/04_prepare_common.R")

run_joeun_cox <- function(data, original, output_dir = ".") {
  out <- file.path(output_dir, "results", "week2", "joeun")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")),
                                            row.names = FALSE, na = "", fileEncoding = "UTF-8")
  required <- c("patient_id", "time_months", "event", "node_group", "age", "size_mm",
                "grade", "er", "pr", "her2", "chemo", "hormone", "cohort")
  stopifnot(all(required %in% names(data)), nrow(data) == 1815L,
            !anyDuplicated(data$patient_id), all(complete.cases(data[required])),
            all(is.finite(data$time_months) & data$time_months > 0),
            sum(data$event == 1L) == 1041L, sum(data$event == 0L) == 774L,
            all(data$event %in% c(0L, 1L)), !is.ordered(data$node_group),
            identical(levels(data$node_group), c("0", "1-3", "4-9", "10+")))
  d <- data[required]
  d$cohort <- droplevels(d$cohort)
  rownames(d) <- d$patient_id
  # 실행 환경의 contrast 옵션에 영향을 받지 않게 기준군 더미 코딩을 고정한다.
  for (v in c("node_group", "grade", "er", "pr", "her2", "chemo", "hormone")) {
    contrasts(d[[v]]) <- contr.treatment(levels(d[[v]]), base = 1)
  }
  forms <- list(
    M1 = Surv(time_months, event) ~ node_group,
    M2 = Surv(time_months, event) ~ node_group + age + size_mm + grade + er + pr + her2,
    M3 = Surv(time_months, event) ~ node_group + age + size_mm + grade + er + pr + her2 + chemo + hormone,
    S_cohort = Surv(time_months, event) ~ node_group + age + size_mm + grade + er + pr + her2 + strata(cohort)
  )
  # 수렴 경고를 조용히 넘겨 결과를 게시하지 않는다.
  fit_one <- function(f) withCallingHandlers(
    coxph(f, data = d, ties = "efron", na.action = na.fail,
          model = TRUE, x = TRUE, y = TRUE, singular.ok = FALSE),
    warning = function(w) stop("Cox 적합 경고: ", conditionMessage(w), call. = FALSE))
  fits <- lapply(forms, fit_one)
  stopifnot(all(vapply(fits, function(f) identical(rownames(f$model), d$patient_id), logical(1))),
            all(vapply(fits, function(f) f$n == 1815L && f$nevent == 1041L, logical(1))),
            all(vapply(fits, function(f) all(is.finite(coef(f))) &&
                         all(is.finite(vcov(f))), logical(1))))

  # 각 모형의 전체 H0: 모든 회귀계수=0. 세 검정은 서로 다른 근사를 사용한다.
  global <- do.call(rbind, lapply(names(fits), function(name) {
    s <- summary(fits[[name]])
    do.call(rbind, lapply(c("logtest", "waldtest", "sctest"), function(kind) {
      z <- s[[kind]]
      data.frame(model = name, test = c(logtest = "LR", waldtest = "Wald", sctest = "Score")[[kind]],
                 n = s$n, events = s$nevent, statistic = unname(z[1]),
                 df = unname(z[2]), p_value = unname(z[3]))
    }))
  }))
  hr <- do.call(rbind, lapply(names(fits), function(name) {
    s <- summary(fits[[name]])
    data.frame(model = name, term = rownames(s$coefficients), n = s$n, events = s$nevent,
               coefficient = s$coefficients[, "coef"], se = s$coefficients[, "se(coef)"],
               HR = s$conf.int[, "exp(coef)"], lower95 = s$conf.int[, "lower .95"],
               upper95 = s$conf.int[, "upper .95"], Wald_z = s$coefficients[, "z"],
               p_value = s$coefficients[, "Pr(>|z|)"], row.names = NULL)
  }))

  # Type III에 해당하는 공동 검정: 다른 항을 모두 유지하고 대상 항만 제외한다.
  joint <- do.call(rbind, lapply(names(fits), function(name) {
    full <- fits[[name]]
    vars <- attr(terms(forms[[name]]), "term.labels")
    vars <- vars[!grepl("^strata\\(", vars)]
    do.call(rbind, lapply(vars, function(v) {
      reduced <- fit_one(update(forms[[name]], paste(". ~ . -", v)))
      stopifnot(identical(rownames(reduced$model), rownames(full$model)))
      statistic <- 2 * (tail(full$loglik, 1) - tail(reduced$loglik, 1))
      df <- length(coef(full)) - length(coef(reduced))
      stopifnot(statistic >= -1e-7, df > 0)
      statistic <- max(0, statistic)
      # 직접 계산한 LR 통계량을 survival의 중첩 모형 비교 출력과 대조한다.
      a <- anova(reduced, full, test = "Chisq")
      stopifnot(isTRUE(all.equal(unname(a$Chisq[2]), unname(statistic), tolerance = 1e-7)))
      data.frame(test_type = "conditional_term_LR", model = name, variable = v,
                 n = full$n, events = full$nevent,
                 reduced_loglik = tail(reduced$loglik, 1), full_loglik = tail(full$loglik, 1),
                 LR = statistic, df = df, p_value = pchisq(statistic, df, lower.tail = FALSE))
    }))
  }))
  node_joint <- joint[joint$variable == "node_group", , drop = FALSE]
  stopifnot(all(node_joint$df == 3L))
  # 보정 전후 HR 차이는 기술적 비교이며 인과효과의 분해가 아니다.
  node_hr <- hr[grepl("^node_group", hr$term), , drop = FALSE]
  comparison <- reshape(node_hr[c("model", "term", "HR", "lower95", "upper95")],
                        idvar = "term", timevar = "model", direction = "wide")
  comparison$HR_ratio_M3_to_M2 <- comparison$HR.M3 / comparison$HR.M2
  comparison$logHR_difference_M3_minus_M2 <- log(comparison$HR.M3) - log(comparison$HR.M2)

  # HR을 일정하게 해석할 수 있는지 먼저 점검한다. 상세 진단은 3주차에 교차 검토한다.
  zph <- lapply(fits, function(f) cox.zph(f, transform = "km", terms = TRUE,
                                       singledf = FALSE, global = TRUE))
  ph <- do.call(rbind, lapply(names(zph), function(name) {
    z <- zph[[name]]$table
    data.frame(model = name, variable = rownames(z), chisq = z[, "chisq"],
               df = z[, "df"], p_value = z[, "p"], row.names = NULL)
  }))

  # PR #5의 7개 열 완전 일치 중복 의심 기록이 공통 표본에 포함되는지 독립 확인한다.
  keys <- c("Age at Diagnosis", "Tumor Size", "Neoplasm Histologic Grade", "ER Status",
            "Nottingham prognostic index", "Relapse Free Status (Months)", "Relapse Free Status")
  cc <- original[complete.cases(original[keys]), , drop = FALSE]
  key <- do.call(paste, c(cc[keys], sep = "\034"))
  repeated <- duplicated(key) | duplicated(key, fromLast = TRUE)
  suspect <- cc[repeated, , drop = FALSE]
  suspect_groups <- split(suspect[["Patient ID"]], key[repeated])
  stopifnot(all(lengths(suspect_groups) == 2L))
  cross_pairs <- sum(vapply(suspect_groups, function(ids)
    any(grepl("^MB-", ids)) && any(grepl("^MTS-T", ids)), logical(1)))
  mb_pairs <- sum(vapply(suspect_groups, function(ids) all(grepl("^MB-", ids)), logical(1)))
  included_suspects <- sum(d$patient_id %in% suspect[["Patient ID"]])
  stopifnot(cross_pairs == 18L, mb_pairs == 1L, included_suspects == 0L)
  qc <- data.frame(check = c("n_common", "events", "censored", "same_ids_all_models",
                             "possible_MB_MTS_pairs", "possible_MB_MB_pairs", "suspect_records_in_common"),
                   value = c(nrow(d), sum(d$event), sum(d$event == 0), 1,
                             cross_pairs, mb_pairs, included_suspects))
  write_table(global, "cox_global_tests")
  write_table(hr, "cox_hr")
  write_table(joint, "cox_term_LR_tests")
  write_table(node_joint, "cox_node_joint_tests")
  write_table(comparison, "cox_node_comparison")
  write_table(ph, "cox_ph_screen")
  write_table(qc, "analysis_checks")
  write_table(data.frame(model = names(forms), formula = vapply(forms,
    function(f) paste(deparse(f), collapse = " "), character(1))), "model_specification")
  capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
  processed <- file.path(output_dir, "data", "processed")
  dir.create(processed, recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(data = d, fits = fits, zph = zph, global = global, hr = hr, joint = joint,
               ph = ph, checks = qc), file.path(processed, "joeun_week2_cox.rds"))
  cat("PASS: identical 1815 patients / 1041 deaths, nested LR verified, suspect records excluded\n")
  print(node_joint, row.names = FALSE)
  print(node_hr, row.names = FALSE)
  print(ph, row.names = FALSE)
  invisible(list(data = d, fits = fits, global = global, hr = hr, joint = joint,
                 ph = ph, checks = qc))
}

joeun_cox <- run_joeun_cox(analysis_common, metabric)
