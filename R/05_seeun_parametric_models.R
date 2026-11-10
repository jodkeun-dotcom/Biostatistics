# =============================================================================
# 2주차 · 세은 — 지수·와이블 모수모형과 적합성 비교 (수업 7장 4절, 64~98쪽)
# - 입력: R/04_prepare_common.R의 analysis_common (공통 표본 1,815명)
# - 모형: Surv(time_months, event) ~ node_group + age + size_mm + grade + er + pr + her2
#         (조은의 기본 보정 Cox 모형 2와 같은 표본·설명변수)
# - 실행: 저장소 최상위 폴더에서 Rscript R/05_seeun_parametric_models.R
# - 결과: results/week2/seeun_*.csv, results/week2/figures/seeun_*.png
# 주의
# - AFT 계수(β)는 log(시간)에 대한 계수다. Cox 계수와 그대로 비교하지 않는다.
#   시간비(time ratio) = exp(β), 와이블 HR = exp(-β / scale), 지수 HR = exp(-β).
# - 자료 범위(공통 표본 관측시간 0.1~351.0개월)를 벗어나는 장기 생존을 예측하지 않는다.
# =============================================================================

suppressPackageStartupMessages(library(survival))

source("R/04_prepare_common.R")          # 01~04 순서대로 실행 → analysis_common
d <- analysis_common
d$cohort <- droplevels(d$cohort)        # 분석계획서 5절: 0명 수준 제거(분석 객체에서만)

out_dir <- "results/week2"
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 0. 표본 확인: 모든 모형이 같은 1,815명을 쓰는지
# -----------------------------------------------------------------------------
stopifnot(nrow(d) == 1815L, sum(d$event == 1L) == 1041L, all(d$time_months > 0),
          identical(levels(d$node_group), c("0", "1-3", "4-9", "10+")),
          !is.ordered(d$node_group))
cat("분석 표본:", nrow(d), "명 / 사망", sum(d$event), "명 / 시간 단위: 개월\n")

Y_formula <- Surv(time_months, event) ~ node_group + age + size_mm + grade + er + pr + her2
Z_formula <- Surv(time_months, event) ~ age + size_mm + grade + er + pr + her2

# -----------------------------------------------------------------------------
# 1. 분포 점검 그래프 (수업 77~81쪽, 94쪽)
#    - 지수: -log S(t) vs t 가 원점을 지나는 직선
#    - 와이블: log(-log S(t)) vs log t 가 직선 (기울기 = 1/scale, 기울기 1이면 지수)
#    - S(t) = 1(첫 사망 전)과 S(t) = 0은 변환이 불가능하므로 제외한다.
# -----------------------------------------------------------------------------
km_all <- survfit(Surv(time_months, event) ~ 1, data = d)
km_grp <- survfit(Surv(time_months, event) ~ node_group, data = d)

km_points <- function(fit) {
  s <- summary(fit, censored = FALSE)       # 사건 시점만
  strata <- if (is.null(s$strata)) rep("All", length(s$time)) else
    sub("node_group=", "", as.character(s$strata))
  data.frame(group = strata, time = s$time, surv = s$surv)
}
pts_all <- km_points(km_all)
pts_grp <- km_points(km_grp)
transformable <- function(p) p$surv > 0 & p$surv < 1
excluded <- data.frame(
  set = c("All", "by node_group"),
  n_event_times = c(nrow(pts_all), nrow(pts_grp)),
  excluded_S_eq_0_or_1 = c(sum(!transformable(pts_all)), sum(!transformable(pts_grp)))
)
cat("\n== 변환 불가 점 (S=0 또는 1) ==\n"); print(excluded, row.names = FALSE)
pts_all <- pts_all[transformable(pts_all), ]
pts_grp <- pts_grp[transformable(pts_grp), ]

grp_cols <- c("0" = "#1b9e77", "1-3" = "#d95f02", "4-9" = "#7570b3", "10+" = "#e7298a")

png(file.path(fig_dir, "seeun_fig1_distribution_check.png"), width = 1600, height = 1200, res = 150)
par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))
# (a) 전체: -log S vs t
plot(pts_all$time, -log(pts_all$surv), type = "s", lwd = 2, col = "black",
     xlab = "Time since diagnosis (months)", ylab = "-log S(t)",
     main = "(a) Exponential check, all (n=1815)")
abline(lm(-log(surv) ~ 0 + time, data = pts_all), lty = 2, col = "grey40")
legend("topleft", c("KM", "LS line through origin"), lty = c(1, 2), col = c("black", "grey40"), bty = "n")
# (b) 전체: log(-log S) vs log t
plot(log(pts_all$time), log(-log(pts_all$surv)), type = "l", lwd = 2,
     xlab = "log(time)", ylab = "log(-log S(t))", main = "(b) Weibull check, all")
fit_line <- lm(log(-log(surv)) ~ log(time), data = pts_all)
abline(fit_line, lty = 2, col = "grey40")
legend("topleft", c(sprintf("LS slope = %.2f (slope 1 = exponential)", coef(fit_line)[2]),
                   "first event at 0.1 month -> leftmost point"), bty = "n")
# (c) 집단별: -log S vs t
plot(NA, xlim = range(pts_grp$time), ylim = range(-log(pts_grp$surv)),
     xlab = "Time since diagnosis (months)", ylab = "-log S(t)",
     main = "(c) Exponential check by node group")
for (g in names(grp_cols)) with(pts_grp[pts_grp$group == g, ],
  lines(time, -log(surv), type = "s", lwd = 2, col = grp_cols[[g]]))
legend("topleft", paste("nodes", names(grp_cols)), col = grp_cols, lwd = 2, bty = "n")
# (d) 집단별: log(-log S) vs log t  (평행하면 비례위험, 직선이면 와이블)
plot(NA, xlim = range(log(pts_grp$time)), ylim = range(log(-log(pts_grp$surv))),
     xlab = "log(time)", ylab = "log(-log S(t))", main = "(d) Weibull check by node group")
for (g in names(grp_cols)) with(pts_grp[pts_grp$group == g, ],
  lines(log(time), log(-log(surv)), type = "l", lwd = 2, col = grp_cols[[g]]))
legend("topleft", paste("nodes", names(grp_cols)), col = grp_cols, lwd = 2, bty = "n")
invisible(dev.off())

# 그래프 보조 수치: 비보정 KM의 log(-log S) ~ log t 최소제곱 기울기.
# 탐색용이며 다변량 모형의 shape 추정치나 비례위험 검정으로 해석하지 않는다.
slopes <- do.call(rbind, lapply(names(grp_cols), function(g) {
  p <- pts_grp[pts_grp$group == g, ]
  f <- lm(log(-log(surv)) ~ log(time), data = p)
  data.frame(node_group = g, n_event_times = nrow(p),
             ls_slope = round(coef(f)[2], 3), r_squared = round(summary(f)$r.squared, 3))
}))
slopes <- rbind(data.frame(node_group = "All", n_event_times = nrow(pts_all),
                           ls_slope = round(coef(fit_line)[2], 3),
                           r_squared = round(summary(fit_line)$r.squared, 3)), slopes)
cat("\n== 비보정 KM log(-log S) vs log t 최소제곱 기울기 (탐색용, shape 추정·검정 아님) ==\n")
print(slopes, row.names = FALSE)
write.csv(slopes, file.path(out_dir, "seeun_loglog_slopes.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 2. 지수·와이블 모형 적합 (같은 표본·같은 설명변수)
# -----------------------------------------------------------------------------
fit_exp  <- survreg(Y_formula, data = d, dist = "exponential")
fit_weib <- survreg(Y_formula, data = d, dist = "weibull")
stopifnot(fit_exp$df.residual + length(coef(fit_exp)) == nrow(d),
          length(fit_weib$linear.predictors) == nrow(d))
cat("\n== 지수 모형 ==\n");   print(summary(fit_exp))
cat("\n== 와이블 모형 ==\n"); print(summary(fit_weib))

# 림프절 집단 공동 검정 (보조): 같은 표본에서 node_group만 뺀 모형과 우도비 검정, df=3
fit_exp_noG  <- survreg(Z_formula, data = d, dist = "exponential")
fit_weib_noG <- survreg(Z_formula, data = d, dist = "weibull")
lr_test <- function(full, reduced, label) {
  stat <- 2 * (full$loglik[2] - reduced$loglik[2])
  df <- length(coef(full)) - length(coef(reduced))   # scale은 두 모형에 공통
  data.frame(test = label, LR_chisq = round(stat, 2), df = df,
             p_value = signif(pchisq(stat, df, lower.tail = FALSE), 3))
}
joint_G <- rbind(lr_test(fit_exp,  fit_exp_noG,  "Exponential: node_group (3 coef) = 0"),
                 lr_test(fit_weib, fit_weib_noG, "Weibull: node_group (3 coef) = 0"))

# 지수 vs 와이블: H0 scale = 1 (shape = 1), 지수는 와이블의 특수한 경우 → df = 1
lr_ew <- 2 * (fit_weib$loglik[2] - fit_exp$loglik[2])
wald_logscale <- summary(fit_weib)$table["Log(scale)", ]
exp_vs_weib <- data.frame(
  test = c("LR: exponential vs Weibull (H0: scale = 1)", "Wald: log(scale) = 0"),
  statistic = round(c(lr_ew, wald_logscale[["z"]]^2), 2), df = 1,
  p_value = signif(c(pchisq(lr_ew, 1, lower.tail = FALSE), wald_logscale[["p"]]), 3))
tests <- rbind(setNames(joint_G, names(exp_vs_weib)), exp_vs_weib)
cat("\n== 가설검정 ==\n"); print(tests, row.names = FALSE)
write.csv(tests, file.path(out_dir, "seeun_parametric_tests.csv"), row.names = FALSE)

# 적합도 비교표: 로그우도는 큰 값(덜 음수), AIC는 작은 값이 유리
n_par <- function(fit) length(coef(fit)) + (fit$dist != "exponential")
fit_table <- data.frame(
  model = c("Exponential", "Weibull"),
  n = nrow(d), events = sum(d$event),
  n_parameters = c(n_par(fit_exp), n_par(fit_weib)),
  loglik = round(c(fit_exp$loglik[2], fit_weib$loglik[2]), 2),
  AIC = round(c(AIC(fit_exp), AIC(fit_weib)), 2),
  scale = round(c(1, fit_weib$scale), 3),
  shape_p = round(c(1, 1 / fit_weib$scale), 3))
stopifnot(all.equal(fit_table$AIC, round(-2 * fit_table$loglik + 2 * fit_table$n_parameters, 2),
                    tolerance = 0.02))
cat("\n== 지수 vs 와이블 적합도 ==\n"); print(fit_table, row.names = FALSE)
write.csv(fit_table, file.path(out_dir, "seeun_model_fit_comparison.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 3. 계수 해석표: AFT 계수, 시간비, 와이블/지수 HR (수업 68~69쪽, 91쪽)
#    와이블 HR = exp(-β/σ). 95% CI는 β와 log σ의 공분산을 반영한 델타 방법.
# -----------------------------------------------------------------------------
coef_table <- function(fit, label) {
  b <- coef(fit)[-1]                                  # 절편 제외
  V <- vcov(fit)
  se_b <- sqrt(diag(V))[names(b)]
  z <- qnorm(0.975)
  if (fit$dist == "exponential") {
    log_hr <- -b; se_hr <- se_b
  } else {
    s <- fit$scale
    log_hr <- -b / s
    se_hr <- sapply(names(b), function(k) {
      g <- c(-1 / s, b[[k]] / s)                       # d/dβ, d/dlogσ of (-β/σ)
      Vk <- V[c(k, "Log(scale)"), c(k, "Log(scale)")]
      sqrt(drop(t(g) %*% Vk %*% g))
    })
  }
  data.frame(model = label, term = names(b),
             beta_AFT = round(b, 4), se = round(se_b, 4),
             p_value = signif(2 * pnorm(-abs(b / se_b)), 3),
             time_ratio = round(exp(b), 3),
             TR_lower = round(exp(b - z * se_b), 3), TR_upper = round(exp(b + z * se_b), 3),
             HR = round(exp(log_hr), 3),
             HR_lower = round(exp(log_hr - z * se_hr), 3), HR_upper = round(exp(log_hr + z * se_hr), 3),
             row.names = NULL)
}
coefs <- rbind(coef_table(fit_exp, "Exponential"), coef_table(fit_weib, "Weibull"))
cat("\n== 계수·시간비·HR ==\n"); print(coefs, row.names = FALSE)
write.csv(coefs, file.path(out_dir, "seeun_parametric_coefficients.csv"), row.names = FALSE)

# 참고: 같은 표본·변수의 Cox HR (조은 담당 주 분석과 비교용, HR 척도에서만 나란히 제시)
fit_cox <- coxph(Y_formula, data = d, ties = "efron")
cox_hr <- summary(fit_cox)$conf.int
hr_compare <- data.frame(
  term = rownames(cox_hr),
  Cox_HR = round(cox_hr[, "exp(coef)"], 3),
  Cox_lower = round(cox_hr[, "lower .95"], 3), Cox_upper = round(cox_hr[, "upper .95"], 3),
  Weibull_HR = coefs$HR[coefs$model == "Weibull"],
  Exponential_HR = coefs$HR[coefs$model == "Exponential"], row.names = NULL)
stopifnot(identical(hr_compare$term, coefs$term[coefs$model == "Weibull"]))
cat("\n== HR 척도 비교 (참고) ==\n"); print(hr_compare, row.names = FALSE)
write.csv(hr_compare, file.path(out_dir, "seeun_hr_scale_comparison.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 4. 보조 그림: 보정 없는 node_group 모형의 적합 생존곡선 vs KM (관측 범위 안에서만)
# -----------------------------------------------------------------------------
fit_exp_G  <- survreg(Surv(time_months, event) ~ node_group, data = d, dist = "exponential")
fit_weib_G <- survreg(Surv(time_months, event) ~ node_group, data = d, dist = "weibull")
t_max <- max(d$time_months)
tt <- seq(0.5, t_max, length.out = 300)
newd <- data.frame(node_group = factor(names(grp_cols), levels = levels(d$node_group)))
surv_curve <- function(fit, i) {
  q <- predict(fit, newdata = newd[i, , drop = FALSE], type = "quantile", p = seq(0.001, 0.999, 0.001))
  approx(q, 1 - seq(0.001, 0.999, 0.001), xout = tt, rule = 2)$y
}
png(file.path(fig_dir, "seeun_fig2_km_vs_parametric.png"), width = 1600, height = 800, res = 150)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
for (spec in list(list(fit = fit_exp_G, name = "Exponential"), list(fit = fit_weib_G, name = "Weibull"))) {
  plot(km_grp, col = grp_cols, lwd = 1.5, conf.int = FALSE, mark.time = FALSE,
       xlab = "Time since diagnosis (months)", ylab = "S(t)",
       main = paste("KM (step) vs", spec$name, "(dashed), unadjusted"), xlim = c(0, t_max))
  for (i in seq_len(nrow(newd))) {
    # 각 집단의 마지막 관측시간까지만 그린다 (자료 범위 밖 외삽 금지)
    g_max <- max(d$time_months[d$node_group == newd$node_group[i]])
    keep <- tt <= g_max
    lines(tt[keep], surv_curve(spec$fit, i)[keep], col = grp_cols[[i]], lty = 2, lwd = 2)
  }
  legend("topright", paste("nodes", names(grp_cols)), col = grp_cols, lwd = 2, bty = "n")
}
invisible(dev.off())

# 60·120개월: KM vs 보정 없는 모수모형 예측 생존확률 (관측 범위 안의 비교)
pred_at <- function(fit, t) sapply(seq_len(nrow(newd)), function(i) {
  lp <- predict(fit, newdata = newd[i, , drop = FALSE], type = "lp")
  1 - psurvreg(t, mean = lp, scale = fit$scale, distribution = fit$dist)
})
km_sum <- summary(km_grp, times = c(60, 120), extend = FALSE)
km_tab <- data.frame(node_group = sub("node_group=", "", km_sum$strata),
                     month = km_sum$time, KM = round(km_sum$surv, 3), n_risk = km_sum$n.risk)
pred_tab <- do.call(rbind, lapply(c(60, 120), function(t) data.frame(
  node_group = names(grp_cols), month = t,
  Exponential = round(pred_at(fit_exp_G, t), 3), Weibull = round(pred_at(fit_weib_G, t), 3))))
surv_check <- merge(km_tab, pred_tab, by = c("node_group", "month"), all.y = TRUE)
surv_check$node_group <- factor(surv_check$node_group, levels = names(grp_cols))
surv_check <- surv_check[order(surv_check$month, surv_check$node_group), ]
cat("\n== 60·120개월 생존확률: KM vs 보정 없는 모수모형 ==\n"); print(surv_check, row.names = FALSE)
write.csv(surv_check, file.path(out_dir, "seeun_survival_60_120_check.csv"), row.names = FALSE)

write.csv(excluded, file.path(out_dir, "seeun_transform_excluded_points.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "seeun_sessionInfo.txt"))
cat("\n완료: 결과표는", out_dir, ", 그림은", fig_dir, "\n")
