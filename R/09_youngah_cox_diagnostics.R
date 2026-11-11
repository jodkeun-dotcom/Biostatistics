# =============================================================================
# 3주차 · 영아 — 기본 보정 Cox(M2) 진단 (이슈 #3, 분석계획서 9절)
# - 모형: Surv(time_months, event) ~ node_group + age + size_mm + grade + er + pr + her2
#         조은 PR #9의 M2와 같은 1,815명·Efron·기준군(0개, 등급 1, Negative)
# - 진단: (1) 비례위험: cox.zph 항별·더미별 검정과 scaled Schoenfeld 잔차 평활선
#         (2) 함수 형태: 나이·종양 크기의 Martingale 잔차와 평활선
#         (3) 영향력: dfbetas와 상위 관측치의 정확한 한 명 제외 재적합
# - 실행: 저장소 최상위 폴더에서 Rscript R/09_youngah_cox_diagnostics.R
# - 결과: results/week3/youngah/*.csv, *.png (Windows 경로 길이를 고려해 이름을 짧게 둔다)
# 원칙
# - 진단만 한다. 모형을 바꾸거나 관측치를 삭제하지 않는다. 한 명 제외 재적합은
#   영향력 크기를 보여 주는 민감도이며, 원래 결과와 함께 보고한다.
# - 림프절은 범주형으로 쓰므로 림프절 개수의 선형성은 점검 대상이 아니다.
# - 진단 검정은 다중비교 보정 없이 탐색적으로 해석하고, 비유의가 가정을 입증하지 않는다.
# =============================================================================

suppressPackageStartupMessages(library(survival))
source("R/04_prepare_common.R")          # 01~04 → analysis_common

GROUPS   <- c("0", "1-3", "4-9", "10+")
M2_RHS   <- ~ node_group + age + size_mm + grade + er + pr + her2
M2_FORM  <- Surv(time_months, event) ~ node_group + age + size_mm + grade + er + pr + her2
NODE_TRM <- c("node_group1-3", "node_group4-9", "node_group10+")

# CSV는 운영체제와 상관없이 LF로 저장한다(Windows 텍스트 모드 변환 방지, PR #10 검증).
write_lf <- function(x, path) {
  con <- file(path, "wb")
  on.exit(close(con))
  write.csv(x, con, row.names = FALSE, na = "")
}

prepare_m2_data <- function(data) {
  vars <- c("patient_id", "time_months", "event", "node_group", "age", "size_mm",
            "grade", "er", "pr", "her2")
  stopifnot(all(vars %in% names(data)), nrow(data) == 1815L, sum(data$event == 1L) == 1041L,
            !anyDuplicated(data$patient_id), all(complete.cases(data[vars])),
            all(data$time_months > 0), identical(levels(data$node_group), GROUPS),
            !is.ordered(data$node_group))
  d <- data[vars]
  # 실행 환경의 contrast 옵션과 무관하게 기준군 더미 코딩을 고정한다(조은 M2와 동일).
  for (v in c("node_group", "grade", "er", "pr", "her2")) {
    contrasts(d[[v]]) <- contr.treatment(levels(d[[v]]), base = 1)
  }
  rownames(d) <- d$patient_id
  d
}

fit_cox <- function(formula, d) withCallingHandlers(
  coxph(formula, data = d, ties = "efron", na.action = na.fail, x = TRUE, model = TRUE),
  warning = function(w) stop("Cox 적합 경고: ", conditionMessage(w), call. = FALSE))

# ---------------------------------------------------------------------------
# 1. 비례위험: 항별(다자유도)·더미별 검정, 시간 변환 민감도
# ---------------------------------------------------------------------------
zph_table <- function(fit, transform, terms) {
  z <- cox.zph(fit, transform = transform, terms = terms, global = TRUE)
  data.frame(transform = transform, level = if (terms) "term" else "coefficient",
             variable = rownames(z$table), chisq = z$table[, "chisq"],
             df = z$table[, "df"], p_value = z$table[, "p"], row.names = NULL)
}

plot_ph <- function(fit, vars, file, ncol) {
  z <- cox.zph(fit, transform = "km", terms = FALSE)
  p1 <- z$table[, "p"]
  png(file, width = 520 * ncol, height = 480 * ceiling(length(vars) / ncol), res = 120)
  on.exit(dev.off())
  par(mfrow = c(ceiling(length(vars) / ncol), ncol), mar = c(4.2, 4.5, 3.2, 1))
  for (v in vars) {
    i <- which(names(coef(fit)) == v)
    # 잔차 점을 빼고 평활선·신뢰띠만 그려 시간에 따른 변화가 보이게 한다(세은 PR #13 의견).
    plot(z[i], resid = FALSE, se = TRUE, lwd = 2, xlab = "Months since diagnosis (KM scale)",
         ylab = "beta(t) (log HR scale)",
         main = sprintf("%s\n1-df PH test p = %s", v, format(signif(p1[v], 3))))
    abline(h = 0, col = "grey60", lty = 3)
    abline(h = coef(fit)[i], col = "red", lty = 2, lwd = 2.5)   # M2의 고정 계수
  }
}

# ---------------------------------------------------------------------------
# 2. 함수 형태: Martingale 잔차
#    (a) 해당 변수를 뺀 모형의 잔차 vs 변수: 평활선 모양이 그 변수에 필요한 함수 형태를 보여 준다.
#    (b) M2 전체 모형의 잔차 vs 변수: 선형항이 맞으면 평활선이 0 근처에서 평평하다.
#    Martingale 잔차는 비대칭이므로 lowess(iter = 0)를 쓴다.
# ---------------------------------------------------------------------------
martingale_panels <- function(d, m2, file) {
  drop_var <- function(v) update(M2_FORM, as.formula(paste(". ~ . -", v)))
  r_full <- resid(m2, type = "martingale")
  panels <- list(
    list(x = d$age, r = resid(fit_cox(drop_var("age"), d), type = "martingale"),
         main = "Age: model without age", xlab = "Age at diagnosis (years)"),
    list(x = d$size_mm, r = resid(fit_cox(drop_var("size_mm"), d), type = "martingale"),
         main = "Tumor size: model without size", xlab = "Tumor size (mm)"),
    list(x = d$age, r = r_full, main = "Age: full M2 residuals", xlab = "Age at diagnosis (years)"),
    list(x = d$size_mm, r = r_full, main = "Tumor size: full M2 residuals", xlab = "Tumor size (mm)"))
  png(file, width = 1400, height = 1100, res = 120)
  on.exit(dev.off())
  par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))
  for (p in panels) {
    plot(p$x, p$r, pch = 16, cex = 0.4, col = adjustcolor("grey30", 0.35),
         xlab = p$xlab, ylab = "Martingale residual", main = p$main)
    lines(lowess(p$x, p$r, iter = 0), col = "blue", lwd = 2.5)
    abline(h = 0, lty = 3, col = "grey50")
  }
  invisible(r_full)
}

# 그림을 보조하는 탐색적 수치: 선형항에 2차항 하나를 더했을 때의 우도비 검정(df = 1).
# 모형을 바꾸자는 결정이 아니라 그림에서 본 곡률의 크기를 같은 표본에서 수치로 확인하는 용도다.
form_checks <- function(d, m2) {
  rows <- lapply(list(c("age", "I(age^2)"), c("size_mm", "I(size_mm^2)")), function(v) {
    f2 <- update(M2_FORM, as.formula(paste(". ~ . +", v[2])))
    m <- fit_cox(f2, d)
    lr <- 2 * (m$loglik[2] - m2$loglik[2])
    data.frame(variable = v[1], added_term = v[2], LR = lr, df = 1L,
               p_value = pchisq(lr, 1, lower.tail = FALSE),
               AIC_linear = AIC(m2), AIC_with_quadratic = AIC(m))
  })
  do.call(rbind, rows)
}

# 함수 형태 후보를 바꿔도 림프절 HR이 유지되는지 보는 탐색적 민감도(모형 채택 아님).
# 후보는 그림 모양에 맞춘 단순한 형태로만 두고(나이 2차항, 크기 로그), 스플라인은 쓰지 않는다.
# 나이 2차항은 poly(age, 2, raw = TRUE) 한 항으로 넣는다. age + I(age^2)와 같은 모형(같은 계수·
# 부분우도)이지만, cox.zph(terms = TRUE)가 나이 전체를 2-df 공동 검정으로 진단한다(조은 PR #16 리뷰).
AGE_Q <- "poly(age, 2, raw = TRUE)"
form_sensitivity <- function(d) {
  forms <- list(
    M2 = M2_FORM,
    age_quadratic = update(M2_FORM, as.formula(paste(". ~ . - age +", AGE_Q))),
    log_size = update(M2_FORM, . ~ . - size_mm + log(size_mm)),
    age_quadratic_log_size = update(M2_FORM, as.formula(
      paste(". ~ . - age +", AGE_Q, "- size_mm + log(size_mm)"))))
  do.call(rbind, lapply(names(forms), function(n) {
    m <- fit_cox(forms[[n]], d)
    ci <- exp(confint(m)[NODE_TRM, , drop = FALSE])
    z <- cox.zph(m, transform = "km", terms = TRUE)$table
    age_row <- grep("age", rownames(z))
    stopifnot(length(age_row) == 1L)      # 나이는 한 항(선형 1-df 또는 2차 2-df)으로만 진단한다
    data.frame(model = n, term = NODE_TRM, n = m$n, events = m$nevent,
               HR = unname(exp(coef(m)[NODE_TRM])), lower95 = unname(ci[, 1]),
               upper95 = unname(ci[, 2]), AIC = AIC(m),
               PH_p_node_group = z["node_group", "p"],
               PH_age_term = rownames(z)[age_row], PH_df_age = z[age_row, "df"],
               PH_p_age = z[age_row, "p"],
               PH_p_global = z["GLOBAL", "p"], row.names = NULL)
  }))
}

# ---------------------------------------------------------------------------
# 3. 영향력: dfbetas(표준화된 계수 변화)와 정확한 한 명 제외 재적합
#    기준선 2/sqrt(n)은 흔히 쓰는 표시 기준이며 삭제 기준이 아니다.
# ---------------------------------------------------------------------------
influence_tables <- function(d, m2, top_k = 10) {
  n <- nrow(d)
  cut <- 2 / sqrt(n)
  dfb <- resid(m2, type = "dfbetas")
  colnames(dfb) <- names(coef(m2))
  stopifnot(nrow(dfb) == n)
  summary_tab <- data.frame(term = colnames(dfb),
                            max_abs_dfbetas = apply(abs(dfb), 2, max),
                            n_over_2_sqrt_n = colSums(abs(dfb) > cut),
                            threshold = cut, row.names = NULL)
  # 림프절 3개 계수에서 |dfbetas|가 가장 큰 환자들
  node_max <- apply(abs(dfb[, NODE_TRM]), 1, max)
  top <- order(node_max, decreasing = TRUE)[seq_len(top_k)]
  top_tab <- data.frame(rank = seq_len(top_k), patient_id = d$patient_id[top],
                        node_group = as.character(d$node_group[top]),
                        time_months = d$time_months[top], event = d$event[top],
                        age = d$age[top], size_mm = d$size_mm[top],
                        grade = as.character(d$grade[top]), er = as.character(d$er[top]),
                        round(dfb[top, NODE_TRM, drop = FALSE], 4), row.names = NULL,
                        check.names = FALSE)
  # 정확한 한 명 제외 재적합: 원래 HR과 나란히 보고한다.
  hr0 <- exp(coef(m2)[NODE_TRM])
  loo <- do.call(rbind, lapply(top, function(i) {
    m <- fit_cox(M2_FORM, d[-i, ])
    hr <- exp(coef(m)[NODE_TRM])
    data.frame(patient_id = d$patient_id[i], term = NODE_TRM, HR_all = unname(hr0),
               HR_without = unname(hr), pct_change = 100 * (unname(hr) / unname(hr0) - 1),
               dfbetas = unname(dfb[i, NODE_TRM]), row.names = NULL)
  }))
  # 계수별로 |dfbetas|가 가장 큰 환자 한 명과, 그 환자를 뺀 재적합의 해당 계수 변화
  by_term <- do.call(rbind, lapply(colnames(dfb), function(v) {
    i <- which.max(abs(dfb[, v]))
    m <- fit_cox(M2_FORM, d[-i, ])
    data.frame(term = v, patient_id = d$patient_id[i], dfbetas = unname(dfb[i, v]),
               node_group = as.character(d$node_group[i]), age = d$age[i],
               size_mm = d$size_mm[i], time_months = d$time_months[i], event = d$event[i],
               coef_all = unname(coef(m2)[v]), coef_without = unname(coef(m)[v]),
               HR_all = unname(exp(coef(m2)[v])), HR_without = unname(exp(coef(m)[v])),
               row.names = NULL)
  }))
  list(dfb = dfb, summary = summary_tab, top = top_tab, loo = loo, by_term = by_term,
       cut = cut, top_idx = top)
}

plot_dfbetas <- function(d, dfb, cut, file) {
  vars <- c(NODE_TRM, "age", "size_mm", "erPositive")
  png(file, width = 1500, height = 950, res = 120)
  on.exit(dev.off())
  par(mfrow = c(2, 3), mar = c(4.2, 4.5, 3, 1))
  for (v in vars) {
    y <- dfb[, v]
    col <- ifelse(abs(y) > cut, "red", adjustcolor("grey30", 0.5))
    lim <- range(c(y, cut, -cut))
    lim <- lim + c(-1, 1) * 0.15 * diff(lim)            # 환자 ID 라벨이 잘리지 않게 여백을 둔다
    plot(seq_along(y), y, type = "h", col = col, xlab = "Patient index",
         ylab = "dfbetas", main = v, ylim = lim)
    abline(h = c(-cut, cut), lty = 2, col = "blue")
    big <- order(abs(y), decreasing = TRUE)[1:3]
    text(big, y[big], d$patient_id[big], pos = ifelse(y[big] > 0, 3, 1), cex = 0.75, xpd = NA)
  }
}

# ---------------------------------------------------------------------------
# 실행
# ---------------------------------------------------------------------------
run_youngah_diagnostics <- function(data, output_dir = ".", make_plots = TRUE) {
  out <- file.path(output_dir, "results", "week3", "youngah")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save <- function(x, name) write_lf(x, file.path(out, paste0(name, ".csv")))
  d  <- prepare_m2_data(data)
  m2 <- fit_cox(M2_FORM, d)
  stopifnot(m2$n == 1815L, m2$nevent == 1041L, identical(names(coef(m2))[1:3], NODE_TRM))

  ph <- rbind(zph_table(m2, "km", TRUE), zph_table(m2, "rank", TRUE),
              zph_table(m2, "identity", TRUE))
  ph_coef <- zph_table(m2, "km", FALSE)
  form <- form_checks(d, m2)
  form_sens <- form_sensitivity(d)
  stopifnot(all(form_sens$n == 1815L), all(form_sens$events == 1041L))
  inf  <- influence_tables(d, m2)
  hr <- data.frame(term = names(coef(m2)), coefficient = unname(coef(m2)),
                   HR = unname(exp(coef(m2))), row.names = NULL)

  save(hr, "m2_coefficients")
  save(ph, "ph_tests_by_term")
  save(ph_coef, "ph_tests_by_coef")
  save(form, "form_quadratic_check")
  save(form_sens, "form_sensitivity_node_hr")
  save(inf$summary, "dfbetas_summary")
  save(inf$top, "dfbetas_top_nodes")
  save(inf$loo, "loo_refit_top_nodes")
  save(inf$by_term, "dfbetas_top_by_term")
  if (make_plots) {
    plot_ph(m2, NODE_TRM, file.path(out, "ph_nodes.png"), ncol = 3)
    plot_ph(m2, c("age", "size_mm", "grade2", "grade3", "erPositive", "prPositive", "her2Positive"),
            file.path(out, "ph_covariates.png"), ncol = 4)
    martingale_panels(d, m2, file.path(out, "martingale.png"))
    plot_dfbetas(d, inf$dfb, inf$cut, file.path(out, "dfbetas.png"))
  }
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))

  cat("\n== M2 HR ==\n");                 print(hr, row.names = FALSE)
  cat("\n== PH 검정(항별, 시간 변환별) ==\n"); print(ph, row.names = FALSE)
  cat("\n== 함수 형태 보조 검정 ==\n");     print(form, row.names = FALSE)
  cat("\n== 함수 형태 민감도: 림프절 HR ==\n"); print(form_sens, row.names = FALSE)
  cat("\n== dfbetas 요약 ==\n");           print(inf$summary, row.names = FALSE)
  cat("\n== 림프절 계수 영향 상위 ==\n");   print(inf$top, row.names = FALSE)
  cat("\n== 한 명 제외 재적합 ==\n");       print(inf$loo, row.names = FALSE)
  cat("\n== 계수별 최대 영향 ==\n");        print(inf$by_term, row.names = FALSE)
  invisible(list(data = d, m2 = m2, ph = ph, ph_coef = ph_coef, form = form, form_sens = form_sens,
                 dfb = inf$dfb, influence = inf$summary, top = inf$top, loo = inf$loo,
                 by_term = inf$by_term,
                 top_idx = inf$top_idx, hr = hr))
}

youngah_diag <- run_youngah_diagnostics(analysis_common)
cat("\n완료: results/week3/youngah\n")
