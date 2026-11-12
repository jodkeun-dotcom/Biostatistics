# =============================================================================
# 3주차 · 세은 — 모수모형 검증·환자 조건별 생존 추정·방법 간 일관성 확인
# 수업 참고: 7장 82~86쪽(survreg 예측), 114·134쪽(Cox 새 자료의 생존함수)
# 실행: 저장소 최상위에서 Rscript R/08_seeun_week3_parametric_checks.R
# 결과: results/week3/seeun/*.csv, results/week3/seeun/figures/*.png
#
# 1) 지수·와이블이 Cox M2와 같은 표본·같은 보정변수로 적합됐는지 재확인
# 2) 실제로 존재하는 환자 조건(범주형은 실제 범주)에서 생존확률·중앙생존기간 추정
#    - "평균 범주" 같은 존재하지 않는 값을 넣지 않는다.
#    - 각 림프절 집단의 마지막 관측시간을 넘는 시점은 추정하지 않는다(외삽 금지).
# 3) KM·log-rank, Cox, 와이블에서 림프절 관련성의 방향이 일관되는지 대조
# 주의: Cox M2와 와이블은 모두 비례위험(HR 일정)을 가정한다. PR #13에서 림프절
#       효과가 첫 60개월에 더 크다는 결과가 있으므로, 아래 추정은 추적기간
#       전체를 하나의 HR로 요약한 모형의 결과다.
# =============================================================================

suppressPackageStartupMessages(library(survival))
source("R/04_prepare_common.R")

d <- analysis_common
out_dir <- "results/week3/seeun"
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
# 팀 규칙(PR #10·#12): 새 CSV는 바이너리 연결로 LF 저장, 계산 객체의 정밀도는 유지
write_lf <- function(x, name) {
  con <- file(file.path(out_dir, paste0(name, ".csv")), "wb")
  on.exit(close(con))
  write.csv(x, con, row.names = FALSE, na = "", eol = "\n")
}
groups <- c("0", "1-3", "4-9", "10+")
stopifnot(nrow(d) == 1815L, sum(d$event) == 1041L, all(d$time_months > 0),
          identical(levels(d$node_group), groups), !is.ordered(d$node_group))

form <- Surv(time_months, event) ~ node_group + age + size_mm + grade + er + pr + her2
fit_exp  <- survreg(form, data = d, dist = "exponential")
fit_weib <- survreg(form, data = d, dist = "weibull")
fit_cox  <- coxph(form, data = d, ties = "efron", x = TRUE, model = TRUE)

# -----------------------------------------------------------------------------
# 1. 같은 표본·같은 설명변수 재확인
# -----------------------------------------------------------------------------
same_rows <- function(fit) nrow(model.frame(fit))
cov_names <- function(fit) setdiff(names(coef(fit)), "(Intercept)")
verify <- data.frame(
  check = c("n_exponential", "n_weibull", "n_cox", "events_all_models",
            "same_covariate_columns_exp_weib_cox", "reference_levels",
            "AIC_exp_minus_weib", "LR_exp_vs_weib_df1_p"),
  value = c(same_rows(fit_exp), same_rows(fit_weib), fit_cox$n,
            sum(d$event),
            identical(cov_names(fit_exp), names(coef(fit_cox))) &&
              identical(cov_names(fit_weib), names(coef(fit_cox))),
            paste(sapply(d[c("node_group", "grade", "er", "pr", "her2")],
                         function(x) levels(x)[1]), collapse = "/"),
            round(AIC(fit_exp) - AIC(fit_weib), 2),
            signif(pchisq(2 * (fit_weib$loglik[2] - fit_exp$loglik[2]), 1, lower.tail = FALSE), 3)))
stopifnot(same_rows(fit_exp) == 1815L, same_rows(fit_weib) == 1815L, fit_cox$n == 1815L,
          identical(cov_names(fit_weib), names(coef(fit_cox))))
# 2주차 결과와 같은 값인지 확인 (재실행 일관성)
wk2 <- read.csv("results/week2/seeun_model_fit_comparison.csv")
stopifnot(isTRUE(all.equal(wk2$AIC, round(c(AIC(fit_exp), AIC(fit_weib)), 2))))
cat("\n== 1. 동일 표본·변수 재확인 ==\n"); print(verify, row.names = FALSE)
write_lf(verify, "seeun_w3_same_sample_check")

# -----------------------------------------------------------------------------
# 2. 환자 조건 지정 (실제 자료에서 가장 흔한 범주 조합 + 나이·크기 중앙값 반올림)
# -----------------------------------------------------------------------------
combo <- with(d, paste(grade, er, pr, her2, sep = "|"))
top <- names(sort(table(combo), decreasing = TRUE))[1]
top_parts <- strsplit(top, "|", fixed = TRUE)[[1]]
profile <- data.frame(
  node_group = factor(groups, levels = groups),
  age = round(median(d$age)), size_mm = round(median(d$size_mm)),
  grade = factor(top_parts[1], levels = levels(d$grade)),
  er = factor(top_parts[2], levels = levels(d$er)),
  pr = factor(top_parts[3], levels = levels(d$pr)),
  her2 = factor(top_parts[4], levels = levels(d$her2)))
# 가상 기준 프로필: 실제로 관측된 범주 조합 + 연속변수 중앙값 (실제 환자 기록 아님)
# 같은 범주 조합(등급·수용체)을 가진 환자 수로 범주 조합이 실제로 관측되는지 확인
match_n <- sapply(groups, function(g) sum(combo == top & d$node_group == g))
profile_desc <- data.frame(
  item = c("나이(년)", "종양 크기(mm)", "등급", "ER", "PR", "HER2",
           paste0("같은 범주 조합의 환자 수: 림프절 ", groups)),
  value = c(profile$age[1], profile$size_mm[1], top_parts, match_n))
cat("\n== 2. 지정 환자 조건 ==\n"); print(profile_desc, row.names = FALSE)
write_lf(profile_desc, "seeun_w3_patient_profile")
stopifnot(all(match_n > 0))

# 각 집단의 마지막 관측시간(외삽 금지 한계)
g_max <- tapply(d$time_months, d$node_group, max)[groups]
times <- c(60, 120)

# 와이블 S(t)와 중앙생존기간의 95% 구간: 추정 계수·log(scale)의 다변량 정규 근사에서
# 뽑은 계수 시뮬레이션에 의한 모형 기반 구간 (원자료 재표본 붓스트랩이 아님)
set.seed(20261111)
B <- 4000
theta <- c(coef(fit_weib), log(fit_weib$scale))
V <- vcov(fit_weib)
stopifnot(identical(colnames(V), c(names(coef(fit_weib)), "Log(scale)")))
draws <- function(n, mu, Sigma) {   # MASS 없이 다변량 정규 난수 (base R)
  L <- chol(Sigma); z <- matrix(rnorm(n * length(mu)), n)
  sweep(z %*% L, 2, mu, "+")
}
TH <- draws(B, theta, V)
X <- model.matrix(delete.response(terms(form)), profile)
stopifnot(identical(colnames(X), names(coef(fit_weib))))
weib_S <- function(t, lp, sigma) exp(-(t / exp(lp))^(1 / sigma))
weib_med <- function(lp, sigma) exp(lp) * log(2)^sigma
p <- ncol(X)
lp_hat <- drop(X %*% coef(fit_weib)); s_hat <- fit_weib$scale
lp_draw <- TH[, 1:p] %*% t(X); s_draw <- exp(TH[, p + 1])
# 해석식 검산: survreg의 quantile 예측과 같아야 한다
stopifnot(isTRUE(all.equal(unname(weib_med(lp_hat, s_hat)),
  unname(predict(fit_weib, newdata = profile, type = "quantile", p = 0.5)), tolerance = 1e-8)))

rows <- list()
for (i in seq_along(groups)) {
  g <- groups[i]
  for (t in times) {
    inside <- t <= g_max[[g]]
    est <- weib_S(t, lp_hat[i], s_hat); sim <- weib_S(t, lp_draw[, i], s_draw)
    rows[[length(rows) + 1]] <- data.frame(model = "Weibull", node_group = g, quantity = paste0("S(", t, ")"),
      estimate = if (inside) est else NA, lower95 = if (inside) quantile(sim, .025) else NA,
      upper95 = if (inside) quantile(sim, .975) else NA,
      note = if (inside) "" else "관측 범위 밖")
  }
  med <- weib_med(lp_hat[i], s_hat); med_sim <- weib_med(lp_draw[, i], s_draw)
  inside <- med <= g_max[[g]]
  rows[[length(rows) + 1]] <- data.frame(model = "Weibull", node_group = g, quantity = "median_months",
    estimate = if (inside) med else NA, lower95 = if (inside) quantile(med_sim, .025) else NA,
    upper95 = if (inside) quantile(med_sim, .975) else NA,
    note = if (inside) "" else sprintf("추정값 %.0f개월 > 마지막 관측 %.0f개월, 보고하지 않음", med, g_max[[g]]))
}

# Cox M2: 같은 환자 조건의 생존함수(Breslow 기저위험, 수업 114·134쪽)
sf <- survfit(fit_cox, newdata = profile, conf.type = "log")
sf_sum <- summary(sf, times = times, extend = TRUE)
med_cox <- quantile(sf, probs = 0.5, conf.int = TRUE)
for (i in seq_along(groups)) {
  g <- groups[i]
  for (k in seq_along(times)) {
    t <- times[k]; inside <- t <= g_max[[g]]
    rows[[length(rows) + 1]] <- data.frame(model = "Cox M2", node_group = g, quantity = paste0("S(", t, ")"),
      estimate = if (inside) sf_sum$surv[k, i] else NA,
      lower95 = if (inside) sf_sum$lower[k, i] else NA, upper95 = if (inside) sf_sum$upper[k, i] else NA,
      note = if (inside) "" else "관측 범위 밖")
  }
  m <- med_cox$quantile[i]; inside <- !is.na(m) && m <= g_max[[g]]
  rows[[length(rows) + 1]] <- data.frame(model = "Cox M2", node_group = g, quantity = "median_months",
    estimate = if (inside) m else NA,
    lower95 = if (inside) med_cox$lower[i] else NA, upper95 = if (inside) med_cox$upper[i] else NA,
    note = if (inside) (if (is.na(med_cox$upper[i])) "상한 추정 불가" else "") else "미도달 또는 관측 범위 밖")
}
pred <- do.call(rbind, rows); rownames(pred) <- NULL
pred$node_group <- factor(pred$node_group, levels = groups)
pred <- pred[order(pred$quantity, pred$node_group, pred$model), ]
cat("\n== 2. 지정 환자의 생존확률·중앙생존기간 ==\n"); print(pred, row.names = FALSE, digits = 3)
write_lf(pred, "seeun_w3_profile_predictions")

# 그림: 같은 환자 조건의 와이블(실선) vs Cox M2(계단) 생존곡선, 집단별 마지막 관측시간까지
cols <- c("0" = "#1b9e77", "1-3" = "#d95f02", "4-9" = "#7570b3", "10+" = "#e7298a")
png(file.path(fig_dir, "seeun_w3_fig1_profile_survival.png"), width = 1500, height = 950, res = 150)
par(mar = c(4.5, 4.5, 4, 1))
plot(NA, xlim = c(0, max(g_max)), ylim = c(0, 1), xlab = "Time since diagnosis (months)",
     ylab = "Predicted S(t)",
     main = sprintf("Same patient profile (age %d, %d mm, grade %s, ER%s PR%s HER2%s)\nWeibull (solid) vs Cox M2 (step), up to each group's last follow-up",
                    profile$age[1], profile$size_mm[1], top_parts[1],
                    ifelse(top_parts[2] == "Positive", "+", "-"), ifelse(top_parts[3] == "Positive", "+", "-"),
                    ifelse(top_parts[4] == "Positive", "+", "-")), cex.main = 0.95)
abline(v = times, col = "grey85", lty = 3)
for (i in seq_along(groups)) {
  g <- groups[i]; tt <- seq(0, g_max[[g]], length.out = 300)
  lines(tt, weib_S(tt, lp_hat[i], s_hat), col = cols[[g]], lwd = 2.5)
  keep <- sf$time <= g_max[[g]]
  lines(c(0, sf$time[keep]), c(1, sf$surv[keep, i]), type = "s", col = cols[[g]], lwd = 1.2, lty = 2)
}
abline(h = 0.5, col = "grey60", lty = 2)
legend("topright", c(paste("nodes", groups), "Weibull", "Cox M2"), bty = "n",
       col = c(cols, "black", "black"), lwd = c(rep(2.5, 4), 2.5, 1.2), lty = c(rep(1, 4), 1, 2))
invisible(dev.off())

# -----------------------------------------------------------------------------
# 3. 방법 간 일관성: 림프절 집단별 방향 (0개 대비)
# -----------------------------------------------------------------------------
km <- read.csv("results/week2/youngah/km_survival_60_120.csv")
km_med <- read.csv("results/week2/youngah/km_median_survival.csv")
lr <- read.csv("results/week2/youngah/logrank_tests.csv")
cox2 <- read.csv("results/week2/joeun/cox_hr.csv")
cox2 <- cox2[cox2$model == "M2" & grepl("^node_group", cox2$term), ]
wb <- read.csv("results/week2/seeun_parametric_coefficients.csv")
wb <- wb[wb$model == "Weibull" & grepl("^node_group", wb$term), ]
stopifnot(nrow(cox2) == 3, nrow(wb) == 3,
          identical(sub("node_group", "", cox2$term), groups[-1]))
km_wide <- function(m) km$survival[km$month == m][match(groups, km$node_group[km$month == m])]
consistency <- data.frame(
  node_group = groups,
  KM_S60 = round(km_wide(60), 3), KM_S120 = round(km_wide(120), 3),
  KM_median_months = round(km_med$median_months[match(groups, km_med$node_group)], 1),
  Cox_M2_HR = c(1, round(cox2$HR, 3)),
  Cox_M2_CI = c("기준", sprintf("%.2f–%.2f", cox2$lower95, cox2$upper95)),
  Weibull_HR = c(1, round(wb$HR, 3)),
  Weibull_time_ratio = c(1, round(wb$time_ratio, 3)))
monotone <- function(x, decreasing) all(diff(x) * ifelse(decreasing, -1, 1) > 0)
direction <- data.frame(
  check = c("KM S(60) 감소 (0 → 10+)", "KM S(120) 감소", "KM 중앙생존기간 감소",
            "Cox M2 HR 증가", "Weibull HR 증가", "Weibull 시간비 감소",
            "Cox vs Weibull HR 최대 상대 차이", "보정 전 log-rank p"),
  result = c(monotone(consistency$KM_S60, TRUE), monotone(consistency$KM_S120, TRUE),
             monotone(consistency$KM_median_months, TRUE),
             monotone(consistency$Cox_M2_HR, FALSE), monotone(consistency$Weibull_HR, FALSE),
             monotone(consistency$Weibull_time_ratio, TRUE),
             sprintf("%.1f%%", 100 * max(abs(wb$HR / cox2$HR - 1))),
             signif(lr$p_value[lr$rho == 0], 3)))
cat("\n== 3. 방법 간 일관성 ==\n"); print(consistency, row.names = FALSE); print(direction, row.names = FALSE)
stopifnot(all(as.logical(direction$result[1:6])))
write_lf(consistency, "seeun_w3_method_consistency")
write_lf(direction, "seeun_w3_direction_checks")

# 60·120개월: 비보정 KM과 비보정(node_group만) 와이블 비교 — 2주차 표를 재사용해 차이만 정리
wk2s <- read.csv("results/week2/seeun_survival_60_120_check.csv")
wk2s$Weibull_minus_KM <- round(wk2s$Weibull - wk2s$KM, 3)
write_lf(wk2s[c("node_group", "month", "n_risk", "KM", "Weibull", "Weibull_minus_KM")],
         "seeun_w3_unadjusted_weibull_vs_km")

# -----------------------------------------------------------------------------
# 4. 외부 자료 출처·분석 대상자 선정 과정 대조 (제출 파일 간 일치)
# -----------------------------------------------------------------------------
raw_path <- "data/raw/brca_metabric_clinical_data.tsv"
# sha256sum(Linux·Rtools) → shasum(macOS) → certutil(Windows 기본 내장) 순서로 찾는다.
# 어떤 도구로 계산했는지 sha_tool에 남긴다. certutil은 실제 Windows 출력 형식을
# 팀에서 아직 확인하지 않았으므로, 그 결과가 다르면 멈추지 않고 경고만 남긴다(아래).
sha_tool <- NA_character_
sha_file <- tryCatch({
  if (nzchar(Sys.which("sha256sum"))) {
    sha_tool <- "sha256sum"
    sub(" .*", "", system2("sha256sum", shQuote(raw_path), stdout = TRUE)[1])
  } else if (nzchar(Sys.which("shasum"))) {
    sha_tool <- "shasum"
    sub(" .*", "", system2("shasum", c("-a", "256", shQuote(raw_path)), stdout = TRUE)[1])
  } else if (.Platform$OS.type == "windows" && nzchar(Sys.which("certutil"))) {
    sha_tool <- "certutil"
    x <- system2("certutil", c("-hashfile", shQuote(normalizePath(raw_path)), "SHA256"), stdout = TRUE)
    h <- tolower(gsub("[^0-9a-fA-F]", "", x))   # 줄마다 16진수만 남긴다
    h <- h[nchar(h) == 64]                         # 64자리인 줄이 해시
    if (length(h)) h[1] else NA_character_
  } else NA_character_
}, error = function(e) NA_character_, warning = function(w) NA_character_)
readme <- readLines("data/README.md", encoding = "UTF-8")
sha_readme <- regmatches(readme, regexpr("[0-9a-f]{64}", readme))
raw <- read.delim(raw_path, check.names = FALSE, na.strings = c("", "NA"))
plan <- readLines("docs/analysis_plan.md", encoding = "UTF-8")
num <- function(s) as.integer(gsub(",", "", s))
plan_row <- function(label) {
  line <- grep(paste0("^\\| ", label, " \\|"), plan, value = TRUE)[1]
  num(trimws(strsplit(line, "|", fixed = TRUE)[[1]][3:5]))
}
avail <- read.csv("results/week1/common_availability.csv")
yq <- read.csv("results/week1/youngah_table2_available_n.csv", check.names = FALSE)
stage_pairs <- list(
  list("원본 전체", "original", 1), list("시간·사건 확인", "survival_available", 2),
  list("시간 > 0", "positive_time_and_event", 3), list("림프절 유효", "basic_time_event_nodes", NA),
  list("기본 보정변수 완전", "adjusted_core_complete", 5),
  list("치료 변수까지 완전", "common_including_treatment", 6))
flow <- do.call(rbind, lapply(stage_pairs, function(s) {
  pl <- plan_row(s[[1]]); av <- avail[avail$stage == s[[2]], ]
  ya <- if (is.na(s[[3]])) c(NA, NA) else unlist(yq[s[[3]], 2:3])
  data.frame(stage = s[[1]], plan_n = pl[1], plan_deaths = pl[2], common_csv_n = av$n,
             common_csv_deaths = av$deceased, youngah_n = ya[1], youngah_deaths = ya[2],
             match = pl[1] == av$n && pl[2] == av$deceased &&
                     (is.na(ya[1]) || (ya[1] == av$n && ya[2] == av$deceased)))
}))
# 림프절 단계는 순서가 다르다: 영아 ③(1,905)은 시간 > 0 적용 전, 공통(1,904)은 적용 후 (0개월 1명 차이)
flow$note <- ifelse(flow$stage == "림프절 유효",
                    sprintf("영아 ③ %d명은 시간 > 0 적용 전 기준(0개월 MB-0284 포함) → 차이 1명", yq[4, 2]), "")
stopifnot(all(flow$match), yq[4, 2] - avail$n[avail$stage == "basic_time_event_nodes"] == 1L)
# SHA 판정
# - 계산 못 함 → "확인 불가"로 기록하고 계속
# - sha256sum·shasum 결과가 다름 → 원본 변경 가능성이므로 멈춘다(stopifnot)
# - certutil 결과가 다름 → 출력 읽기 문제일 수도 있으므로 멈추지 않고 경고,
#   사용자가 docs/RUN_GUIDE.md의 certutil 명령으로 직접 확인한다
sha_ok <- !is.na(sha_file) && identical(sha_file, sha_readme[1])
sha_result <- if (is.na(sha_file)) "계산 도구 없음(확인 불가)" else if (sha_ok) "TRUE" else
  if (identical(sha_tool, "certutil")) "certutil 결과 불일치(경고, 수동 확인 필요)" else "FALSE"
if (sha_result == "certutil 결과 불일치(경고, 수동 확인 필요)") {
  warning("certutil로 계산한 원본 SHA-256이 data/README.md 값과 다릅니다. ",
          "출력 형식 차이일 수 있으니 docs/RUN_GUIDE.md의 certutil 명령으로 직접 확인하세요.",
          call. = FALSE)
}
source_check <- data.frame(
  check = c("원본 SHA-256 = data/README", "원본 행 수", "원본 열 수", "고유 Patient ID",
            "출처 링크(cBioPortal brca_metabric) 기재", "원 연구(Curtis 2012) 기재",
            "최종 분석 인원 = 분석계획서", "최종 사망 수 = 분석계획서"),
  result = c(sha_result,
             nrow(raw) == 2509L, ncol(raw) == 39L, length(unique(raw[["Patient ID"]])) == 2509L,
             any(grepl("cbioportal.org/study/summary\\?id=brca_metabric", readme)),
             any(grepl("Curtis", readme)),
             nrow(d) == plan_row("치료 변수까지 완전")[1], sum(d$event) == plan_row("치료 변수까지 완전")[2]))
cat("\n== 4. 출처·대상자 선정 대조 ==\n"); print(source_check, row.names = FALSE); print(flow, row.names = FALSE)
stopifnot(all(source_check$result %in% c("TRUE", "계산 도구 없음(확인 불가)",
                                         "certutil 결과 불일치(경고, 수동 확인 필요)")))
source_check$detail <- c(paste("계산 도구:", ifelse(is.na(sha_tool), "없음", sha_tool)),
                         rep("", nrow(source_check) - 1))
write_lf(source_check, "seeun_w3_source_check")
write_lf(flow, "seeun_w3_selection_flow_check")

capture.output(sessionInfo(), file = file.path(out_dir, "seeun_w3_sessionInfo.txt"))
cat("\nPASS: 같은 1,815명·변수, 실제 범주 조건, 관측 범위 안 추정, 방법 간 방향 일치\n")
