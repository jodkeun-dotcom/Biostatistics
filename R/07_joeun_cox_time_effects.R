# 3주차 조은: PH 확인 및 사전 지정 60개월 시간 효과의 보조 분석.
# 실행: 저장소 최상위에서 Rscript R/07_joeun_cox_time_effects.R
# 기존 M2와 전처리는 변경하지 않으며 영아의 전체 진단을 대체하지 않는다.
suppressPackageStartupMessages(library(survival))
source("R/04_prepare_common.R")

split_at_60 <- function(d) {
  survSplit(Surv(time_months, event) ~ ., data = d, cut = 60,
            start = "tstart", end = "time_months", episode = "period")
}

run_joeun_time_effects <- function(data, output_dir = ".", make_plots = TRUE) {
  out <- file.path(output_dir, "results", "week3", "joeun")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write_table <- function(x, name) {
    # 새 결과만 LF로 저장. 출력 반올림 규칙은 팀에서 아직 확정하지 않았다.
    con <- file(file.path(out, paste0(name, ".csv")), "wb")
    on.exit(close(con))
    write.csv(x, con, row.names = FALSE, na = "", eol = "\n")
  }
  required <- c("patient_id", "time_months", "event", "node_group", "age",
                "size_mm", "grade", "er", "pr", "her2")
  stopifnot(all(required %in% names(data)), nrow(data) == 1815L,
            !anyDuplicated(data$patient_id), all(complete.cases(data[required])),
            all(data$time_months > 0 & is.finite(data$time_months)),
            all(data$event %in% 0:1), sum(data$event) == 1041L,
            identical(levels(data$node_group), c("0", "1-3", "4-9", "10+")),
            !is.ordered(data$node_group))
  d <- data[required]
  for (v in c("node_group", "grade", "er", "pr", "her2")) {
    contrasts(d[[v]]) <- contr.treatment(levels(d[[v]]), base = 1)
  }
  rhs <- ~ node_group + age + size_mm + grade + er + pr + her2
  x <- model.matrix(rhs, data = d)[, -1, drop = FALSE]
  stopifnot(ncol(x) == 10L,
            identical(colnames(x)[1:3], c("node_group1-3", "node_group4-9", "node_group10+")))
  map <- data.frame(column = paste0("x", seq_len(ncol(x))), term = colnames(x),
                    variable = attr(terms(rhs), "term.labels")[attr(model.matrix(rhs, d), "assign")[-1]])
  colnames(x) <- map$column
  d <- cbind(d, x)
  rownames(d) <- d$patient_id
  fit <- function(formula, dd) withCallingHandlers(
    coxph(formula, data = dd, ties = "efron", na.action = na.fail,
          singular.ok = FALSE, x = TRUE, y = TRUE, model = TRUE),
    warning = function(w) stop("Cox fit warning: ", conditionMessage(w), call. = FALSE))
  baseline_formula <- Surv(time_months, event) ~ node_group + age + size_mm + grade + er + pr + her2
  baseline <- fit(baseline_formula, d)
  s <- split_at_60(d)
  stopifnot(identical(sort(unique(s$patient_id)), sort(d$patient_id)),
            sum(s$event) == sum(d$event), all(s$tstart < s$time_months),
            all(s$time_months[s$period == 1] <= 60),
            all(s$tstart[s$period == 2] == 60))
  # 적합 전에 구간×집단별 기여 인원·사건을 확인한다.
  counts <- do.call(rbind, lapply(1:2, function(k) do.call(rbind, lapply(levels(d$node_group), function(g) {
    dd <- s[s$period == k & s$node_group == g, ]
    data.frame(interval = c("(0,60]", "(60,max]")[k], group = g,
               patients_contributing = length(unique(dd$patient_id)), deaths = sum(dd$event),
               person_months = sum(dd$time_months - dd$tstart))
  }))))
  stopifnot(all(counts$deaths > 0)) # 필요조건이며 이것만으로 안정성을 보장하지 않는다.
  for (j in seq_len(nrow(map))) s[[paste0("dx", j)]] <- s[[map$column[j]]] * (s$period == 2)
  make_formula <- function(extra = character(), nodes = TRUE) {
    cols <- if (nodes) map$column else map$column[-(1:3)]
    reformulate(c(cols, extra, "strata(period)"), "Surv(tstart, time_months, event)")
  }
  fits <- list(constant_split = fit(make_formula(), s),
               node_60 = fit(make_formula(paste0("dx", 1:3)), s),
               all_60 = fit(make_formula(paste0("dx", 1:10)), s))
  stopifnot(isTRUE(all.equal(unname(coef(baseline)), unname(coef(fits$constant_split)), tolerance = 1e-8)),
            abs(tail(baseline$loglik, 1) - tail(fits$constant_split$loglik, 1)) < 1e-7)
  for (f in fits) stopifnot(all(is.finite(coef(f))), all(is.finite(vcov(f))), f$nevent == 1041L)
  period_formula <- Surv(tstart, time_months, event) ~ node_group + age + size_mm + grade + er + pr + her2
  period_fits <- lapply(1:2, function(k) fit(period_formula, s[s$period == k, ]))
  # 모든 계수의 시간 효과 모형은 독립적인 구간별 적합과 일치해야 한다.
  b <- coef(fits$all_60)
  p <- nrow(map)
  contrast <- cbind(diag(p), diag(p))
  stopifnot(isTRUE(all.equal(unname(b[1:p]), unname(coef(period_fits[[1]])), tolerance = 1e-7)),
            isTRUE(all.equal(unname(b[1:p] + b[p + 1:p]), unname(coef(period_fits[[2]])), tolerance = 1e-7)),
            isTRUE(all.equal(unname(contrast %*% vcov(fits$all_60) %*% t(contrast)),
                             unname(vcov(period_fits[[2]])), tolerance = 1e-7)),
            abs(tail(fits$all_60$loglik, 1) - sum(vapply(period_fits, function(f) tail(f$loglik, 1), numeric(1)))) < 1e-7)
  lr_row <- function(reduced, full, name) {
    stat <- 2 * (tail(full$loglik, 1) - tail(reduced$loglik, 1))
    df <- length(coef(full)) - length(coef(reduced))
    stopifnot(stat >= -1e-7, df > 0)
    stat <- max(0, stat)
    data.frame(test = name, LR = stat, df = df, p_value = pchisq(stat, df, lower.tail = FALSE))
  }
  tests <- rbind(
    lr_row(fits$constant_split, fits$node_60, "node_time_change_3df"),
    lr_row(fits$node_60, fits$all_60, "covariate_time_change_given_node_7df"),
    lr_row(fit(make_formula(paste0("dx", 4:10), nodes = FALSE), s), fits$all_60, "node_association_any_period_6df"),
    lr_row(fit(make_formula(paste0("dx", 4:10)), s), fits$all_60, "node_time_change_adjusted_covariate_time_3df"))
  stopifnot(identical(tests$df, c(3L, 7L, 6L, 3L)))
  hr_rows <- function(f, name, varying) {
    do.call(rbind, lapply(1:3, function(j) do.call(rbind, lapply(1:2, function(k) {
      a <- setNames(rep(0, length(coef(f))), names(coef(f)))
      a[paste0("x", j)] <- 1
      if (k == 2 && varying) a[paste0("dx", j)] <- 1
      est <- sum(a * coef(f)); se <- sqrt(drop(t(a) %*% vcov(f) %*% a))
      data.frame(model = name, group = levels(d$node_group)[j + 1], reference = "0",
                 interval = c("(0,60]", "(60,max]")[k], log_HR = est, se = se,
                 HR = exp(est), lower95 = exp(est - qnorm(.975)*se),
                 upper95 = exp(est + qnorm(.975)*se), p_value = 2*pnorm(-abs(est/se)))
    }))))
  }
  hr <- do.call(rbind, lapply(names(fits), function(n) hr_rows(fits[[n]], n, n != "constant_split")))
  ph_table <- function(f, label, terms = TRUE) {
    z <- cox.zph(f, transform = "km", terms = terms, singledf = FALSE, global = TRUE)
    t <- z$table
    list(zph = z, table = data.frame(model = label, variable = rownames(t),
                                    chisq = t[, "chisq"], df = t[, "df"], p_value = t[, "p"], row.names = NULL))
  }
  base_ph <- ph_table(baseline, "M2_baseline")
  period_ph <- lapply(1:2, function(k) ph_table(period_fits[[k]], c("all_60_early", "all_60_late")[k]))
  remaining_ph <- do.call(rbind, lapply(period_ph, `[[`, "table"))
  # 구간 내에서도 인자는 항 전체의 다자유도 검정으로 진단한다.
  write_table(base_ph$table, "baseline_ph_tests")
  write_table(remaining_ph, "within_period_ph_tests")
  write_table(counts, "interval_counts")
  write_table(hr, "node_hr_by_interval")
  write_table(tests, "time_effect_LR_tests")
  write_table(map, "design_columns")
  specs <- data.frame(model = c("M2_baseline", names(fits)),
                      formula = c(paste(deparse(baseline_formula), collapse = " "),
                                  vapply(fits, function(f) paste(deparse(formula(f)), collapse = " "), character(1))))
  write_table(specs, "model_specification")
  if (make_plots) {
    draw <- function(path, indices, labels) {
      png(file.path(out, path), width = 1600, height = 1050, res = 130)
      on.exit(dev.off())
      par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
      z <- cox.zph(baseline, terms = FALSE, transform = "km")
      for (j in seq_along(indices)) {
        i <- indices[j]
        plot(z, var = i, resid = TRUE, se = TRUE, main = labels[j])
        abline(h = coef(baseline)[i], col = "red", lty = 2)
      }
    }
    draw("baseline_schoenfeld_nodes.png", 1:3, map$term[1:3])
    draw("baseline_schoenfeld_covariates_1.png", 4:7, map$term[4:7])
    draw("baseline_schoenfeld_covariates_2.png", 8:10, map$term[8:10])
    png(file.path(out, "within_period_schoenfeld_nodes.png"), width = 1600, height = 1400, res = 130)
    tryCatch({
      par(mfrow = c(3, 2), mar = c(4, 4, 3, 1))
      zs <- lapply(period_fits, function(f) cox.zph(f, terms = FALSE, transform = "km"))
      for (j in 1:3) for (k in 1:2) {
        plot(zs[[k]], var = j, resid = TRUE, se = TRUE,
             main = paste(map$term[j], c("0-60 months", ">60 months")[k]))
        abline(h = coef(period_fits[[k]])[j], col = "red", lty = 2)
      }
    }, finally = dev.off())
  }
  checks <- data.frame(check = c("patients", "deaths", "censored", "split_rows", "cut_months",
                                 "split_constant_matches_M2", "all_time_matches_independent_periods"),
                       value = c(nrow(d), sum(d$event), sum(d$event == 0), nrow(s), 60, 1, 1))
  write_table(checks, "analysis_checks")
  capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
  invisible(list(baseline = baseline, fits = fits, period_fits = period_fits, split_data = s,
                 ph = base_ph$table, remaining_ph = remaining_ph, hr = hr, tests = tests,
                 counts = counts, checks = checks))
}

joeun_time_effects <- run_joeun_time_effects(analysis_common)
print(joeun_time_effects$tests, row.names = FALSE)
print(joeun_time_effects$hr, row.names = FALSE)
print(joeun_time_effects$remaining_ph, row.names = FALSE)
cat("PASS: 1815 patients, fixed 60-month split, exact-risk-set and independent-period checks\n")
