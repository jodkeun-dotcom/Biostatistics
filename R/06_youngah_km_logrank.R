# =============================================================================
# 2주차 · 영아 — 기술통계·Kaplan–Meier·log-rank (이슈 #2, 분석계획서 6·7·8절)
# - 입력: R/04_prepare_common.R의 analysis_common (주 분석 1,815명)
#         R/03_prepare_nodes_and_eligibility.R의 analysis_basic (보조 1,904명)
# - 실행: 저장소 최상위 폴더에서 Rscript R/06_youngah_km_logrank.R
# - 결과: results/week2/youngah/*.csv, results/week2/youngah/figures/*.png
# 원칙
# - 시간 단위는 개월, 사건은 모든 원인 사망 1·중도절단 0, 집단 순서 0 / 1-3 / 4-9 / 10+.
# - 중앙생존기간은 KM이 0.5에 도달한 경우만 추정하고, 미도달이면 "미도달"로 둔다.
# - 주 검정은 조은의 보정 Cox 공동 검정이다. log-rank는 보정 전 집단 비교다.
# - 사후 6쌍 비교는 전체 log-rank p < 0.05일 때만 시행하고 Holm으로 보정한다.
# - 보조 가중 log-rank(rho = 1)는 사전 지정 보조 검정이며 곡선 교차의 해결책이 아니다.
# =============================================================================

suppressPackageStartupMessages(library(survival))
source("R/04_prepare_common.R")          # 01~04 → analysis_common, analysis_basic

KM_TIMES   <- c(60, 120)                 # 5년·10년 생존확률
RISK_TIMES <- seq(0, 300, by = 60)       # 위험집단 수 표시 시점(개월)
GROUPS     <- c("0", "1-3", "4-9", "10+")
GROUP_COLS <- c("0" = "#1b9e77", "1-3" = "#d95f02", "4-9" = "#7570b3", "10+" = "#e7298a")

check_sample <- function(d, n, events) {
  stopifnot(nrow(d) == n, sum(d$event == 1L) == events, all(d$event %in% c(0L, 1L)),
            all(is.finite(d$time_months) & d$time_months > 0),
            identical(levels(d$node_group), GROUPS), !is.ordered(d$node_group),
            !anyNA(d$node_group), !anyDuplicated(d[["Patient ID"]]))
}

# ---------------------------------------------------------------------------
# 1. 기술통계표: 림프절 집단별 환자 특성
# ---------------------------------------------------------------------------
fmt_pct    <- function(k, n) sprintf("%d (%.1f%%)", k, 100 * k / n)
fmt_meansd <- function(x) sprintf("%.1f (%.1f)", mean(x), sd(x))
fmt_iqr    <- function(x) {
  q <- quantile(x, c(.5, .25, .75), names = FALSE)
  sprintf("%.1f [%.1f, %.1f]", q[1], q[2], q[3])
}
# 추적기간 중앙값: 사건과 중도절단을 뒤바꾼 역 KM(reverse KM)의 중앙값
followup_median <- function(x) {
  fit <- survfit(Surv(time_months, 1L - event) ~ 1, data = x)
  m <- unname(summary(fit)$table["median"])
  if (is.na(m)) "미도달" else sprintf("%.1f", m)
}

characteristics <- function(d) {
  parts <- c(split(d, d$node_group), list("전체" = d))
  rows <- list(
    c("인원", vapply(parts, function(x) as.character(nrow(x)), "")),
    c("사망", vapply(parts, function(x) fmt_pct(sum(x$event == 1L), nrow(x)), "")),
    c("중도절단", vapply(parts, function(x) fmt_pct(sum(x$event == 0L), nrow(x)), "")),
    c("추적기간 중앙값(개월, 역 KM)", vapply(parts, followup_median, "")),
    c("진단 나이(년), 평균 (SD)", vapply(parts, function(x) fmt_meansd(x$age), "")),
    c("진단 나이(년), 중앙값 [IQR]", vapply(parts, function(x) fmt_iqr(x$age), "")),
    c("종양 크기(mm), 중앙값 [IQR]", vapply(parts, function(x) fmt_iqr(x$size_mm), ""))
  )
  add_levels <- function(var, label, lv) {
    lapply(lv, function(l) c(paste0(label, " ", l),
      vapply(parts, function(x) fmt_pct(sum(x[[var]] == l), nrow(x)), "")))
  }
  rows <- c(rows,
            add_levels("grade", "등급", levels(d$grade)),
            add_levels("er", "ER", "Positive"),
            add_levels("pr", "PR", "Positive"),
            add_levels("her2", "HER2", "Positive"),
            add_levels("chemo", "항암치료", "YES"),
            add_levels("hormone", "호르몬치료", "YES"),
            add_levels("cohort", "Cohort", levels(droplevels(d$cohort))))
  out <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(out) <- c("특성", paste0("림프절 ", GROUPS), "전체")
  out
}

# ---------------------------------------------------------------------------
# 2. KM 생존확률(60·120개월)·중앙생존기간·위험집단 수
#    95% CI는 survfit 기본값(log 변환, Greenwood 분산)이다.
# ---------------------------------------------------------------------------
# 층이 하나뿐인 survfit은 strata가 없으므로 집단 이름을 따로 붙인다.
strata_names <- function(km) {
  if (is.null(km$strata)) "All" else sub("node_group=", "", names(km$strata))
}

km_at_times <- function(km, times) {
  s <- summary(km, times = times, extend = TRUE)
  grp <- if (is.null(s$strata)) rep(strata_names(km), length(s$time)) else
    sub("node_group=", "", as.character(s$strata))
  out <- data.frame(node_group = grp,
                    month = s$time, n_risk = s$n.risk,
                    survival = s$surv, lower95 = s$lower, upper95 = s$upper)
  # 해당 시점까지 추적된 사람이 없으면(위험집단 0) 추정 불가로 둔다.
  beyond <- out$n_risk == 0
  out[beyond, c("survival", "lower95", "upper95")] <- NA
  out$note <- ifelse(beyond, "추정 불가(추적 부족)", "")
  out
}

km_medians <- function(km) {
  tab <- summary(km)$table
  if (is.null(dim(tab))) tab <- matrix(tab, nrow = 1, dimnames = list(strata_names(km), names(tab)))
  med <- unname(tab[, "median"]); lcl <- unname(tab[, "0.95LCL"]); ucl <- unname(tab[, "0.95UCL"])
  show <- function(x, missing) ifelse(is.na(x), missing, sprintf("%.1f", x))
  data.frame(node_group = sub("node_group=", "", rownames(tab)),
             n = unname(tab[, "records"]), events = unname(tab[, "events"]),
             median_months = med, lower95 = lcl, upper95 = ucl,
             median_report = show(med, "미도달"),
             ci_report = ifelse(is.na(med), "추정 불가",
                                paste0(show(lcl, "추정 불가"), " – ", show(ucl, "추정 불가(상한 미도달)"))),
             row.names = NULL)
}

risk_table <- function(km, times) {
  s <- summary(km, times = times, extend = TRUE)
  out <- data.frame(node_group = sub("node_group=", "", as.character(s$strata)),
                    month = s$time, n_risk = s$n.risk)
  wide <- reshape(out, idvar = "node_group", timevar = "month", direction = "wide")
  names(wide) <- sub("n_risk.", "month_", names(wide), fixed = TRUE)
  wide[match(GROUPS, wide$node_group), ]
}

# ---------------------------------------------------------------------------
# 3. log-rank: 전체(rho = 0) + 사전 지정 보조 가중(rho = 1), 조건부 사후 6쌍(Holm)
# ---------------------------------------------------------------------------
# rho = 1이면 survdiff의 obs·exp는 가중합이므로, 사망 수는 자료에서 따로 센다.
logrank_row <- function(sd, label, rho, events) {
  df <- length(sd$n) - 1L
  data.frame(test = label, rho = rho, n = sum(sd$n), events = events,
             chisq = sd$chisq, df = df, p_value = pchisq(sd$chisq, df, lower.tail = FALSE))
}

observed_expected <- function(sd, rho) {
  data.frame(node_group = sub("node_group=", "", names(sd$n)), n = as.integer(sd$n),
             scale = if (rho == 0) "사망 수" else "가중합(Peto-Peto)",
             observed = sd$obs, expected = sd$exp, O_over_E = sd$obs / sd$exp,
             row.names = NULL)
}

pairwise_logrank <- function(d) {
  pairs <- combn(GROUPS, 2, simplify = FALSE)
  out <- do.call(rbind, lapply(pairs, function(p) {
    sub_d <- d[d$node_group %in% p, ]
    sub_d$node_group <- droplevels(sub_d$node_group)
    sd <- survdiff(Surv(time_months, event) ~ node_group, data = sub_d, rho = 0)
    data.frame(comparison = paste(p, collapse = " vs "), n = sum(sd$n), events = sum(sd$obs),
               chisq = sd$chisq, df = 1L, p_raw = pchisq(sd$chisq, 1, lower.tail = FALSE))
  }))
  out$p_holm <- p.adjust(out$p_raw, method = "holm")   # 6개 p값을 한 묶음으로 보정
  out$significant_holm_0.05 <- out$p_holm < 0.05
  out
}

# ---------------------------------------------------------------------------
# 4. 곡선 교차 점검: 림프절이 적은 집단의 KM이 많은 집단보다 낮아지는 구간
#    두 집단 모두 관측이 있는 시간(각 집단 마지막 관측시간 중 작은 값)까지만 비교한다.
# ---------------------------------------------------------------------------
crossing_check <- function(d, km) {
  event_times <- sort(unique(d$time_months[d$event == 1L]))
  last_time <- tapply(d$time_months, d$node_group, max)
  pairs <- combn(GROUPS, 2, simplify = FALSE)
  do.call(rbind, lapply(pairs, function(p) {
    upto <- min(last_time[p])
    grid <- event_times[event_times <= upto]
    s <- summary(km, times = grid, extend = TRUE)
    grp <- sub("node_group=", "", as.character(s$strata))
    s_a <- s$surv[grp == p[1]]; s_b <- s$surv[grp == p[2]]
    reversed <- s_a < s_b - 1e-12                       # 적은 쪽 생존이 더 낮음 = 순서 역전
    data.frame(comparison = paste(p, collapse = " vs "),
               compared_up_to_month = upto, n_event_times = length(grid),
               n_reversed = sum(reversed),
               first_reversed_month = if (any(reversed)) min(grid[reversed]) else NA_real_,
               last_reversed_month = if (any(reversed)) max(grid[reversed]) else NA_real_,
               max_gap_reversed = if (any(reversed)) max(s_b[reversed] - s_a[reversed]) else 0)
  }))
}

# ---------------------------------------------------------------------------
# 5. 그림: KM 곡선(중도절단 표시 + 위험집단 수), 집단별 95% CI
# ---------------------------------------------------------------------------
plot_km <- function(km, risk, file, n, events, title) {
  png(file, width = 1600, height = 1150, res = 150)
  on.exit(dev.off())
  par(mar = c(10, 6, 3, 1.5))
  plot(km, col = GROUP_COLS, lwd = 2, mark.time = TRUE, pch = 3, cex = 0.6,
       xaxt = "n", xlim = c(0, 360), xlab = "", ylab = "Overall survival probability",
       main = title)
  axis(1, at = seq(0, 360, 60))
  mtext("Months since diagnosis", side = 1, line = 2.3)
  abline(v = KM_TIMES, lty = 3, col = "grey60")
  legend("bottomleft", paste0("Positive nodes ", GROUPS, " (n=", km$n, ")"),
         col = GROUP_COLS, lwd = 2, bty = "n")
  legend("topright", c("+ censored", sprintf("n = %d, deaths = %d", n, events)), bty = "n")
  mtext("Number at risk", side = 1, line = 3.8, adj = 0, at = -40, font = 2, cex = 0.85)
  for (i in seq_along(GROUPS)) {
    r <- unlist(risk[risk$node_group == GROUPS[i], -1])
    mtext(GROUPS[i], side = 1, line = 3.8 + i, at = -30, col = GROUP_COLS[[i]], cex = 0.85, adj = 0)
    mtext(r, side = 1, line = 3.8 + i, at = RISK_TIMES, col = GROUP_COLS[[i]], cex = 0.85)
  }
}

# 점선은 survfit 기본 95% CI(log 변환, Greenwood 분산)이며 범례에 그 방식을 적는다.
# 각 패널 아래에 그 집단의 시점별 위험집단 수를 적어 후반 추정의 정보량을 보이게 한다.
# 위험집단 수는 그림 1·km_number_at_risk.csv와 같은 risk 표를 쓰고, 집단별 적합과 일치하는지 확인한다.
plot_km_ci <- function(d, risk, file) {
  png(file, width = 1600, height = 1400, res = 150)
  on.exit(dev.off())
  par(mfrow = c(2, 2), mar = c(7.2, 4.5, 3, 1))
  for (g in GROUPS) {
    x <- d[d$node_group == g, ]
    fit <- survfit(Surv(time_months, event) ~ 1, data = x)
    stopifnot(fit$conf.type == "log")
    r <- unlist(risk[risk$node_group == g, -1], use.names = FALSE)
    stopifnot(identical(as.integer(r),
                        as.integer(summary(fit, times = RISK_TIMES, extend = TRUE)$n.risk)))
    plot(fit, conf.int = TRUE, col = GROUP_COLS[[g]], lwd = c(2, 1, 1), lty = c(1, 2, 2),
         mark.time = TRUE, pch = 3, cex = 0.5, xlim = c(0, 360), xaxt = "n",
         xlab = "", ylab = "Survival probability",
         main = sprintf("Positive nodes %s (n=%d, deaths=%d)", g, nrow(x), sum(x$event)))
    axis(1, at = seq(0, 360, 60))
    mtext("Months since diagnosis", side = 1, line = 2.3, cex = 0.8)
    abline(v = KM_TIMES, lty = 3, col = "grey60")
    abline(h = 0.5, lty = 3, col = "grey80")
    legend("topright", c("Kaplan-Meier estimate",
                         "95% CI (log transform, Greenwood variance)", "Censored"),
           col = GROUP_COLS[[g]], lty = c(1, 2, NA), lwd = c(2, 1, NA),
           pch = c(NA, NA, 3), bty = "n", cex = 0.75)
    mtext("At risk", side = 1, line = 4.2, at = -25, adj = 1, font = 2, cex = 0.7)
    mtext(r, side = 1, line = 4.2, at = RISK_TIMES, col = GROUP_COLS[[g]], cex = 0.75)
  }
}

# ---------------------------------------------------------------------------
# 실행
# ---------------------------------------------------------------------------
run_youngah_km <- function(main, basic, output_dir = ".") {
  out <- file.path(output_dir, "results", "week2", "youngah")
  fig <- file.path(out, "figures")
  dir.create(fig, recursive = TRUE, showWarnings = FALSE)
  save <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")),
                                      row.names = FALSE, na = "", fileEncoding = "UTF-8")
  check_sample(main, 1815L, 1041L)
  check_sample(basic, 1904L, 1104L)
  stopifnot(all(main[["Patient ID"]] %in% basic[["Patient ID"]]))

  Y <- Surv(time_months, event) ~ node_group
  km      <- survfit(Y, data = main)
  km_aux  <- survfit(Y, data = basic)
  stopifnot(identical(names(km$strata), paste0("node_group=", GROUPS)))

  desc     <- characteristics(main)
  surv_tab <- km_at_times(km, KM_TIMES)
  med_tab  <- km_medians(km)
  risk     <- risk_table(km, RISK_TIMES)

  lr0 <- survdiff(Y, data = main, rho = 0)
  lr1 <- survdiff(Y, data = main, rho = 1)
  ev_main <- sum(main$event)
  tests <- rbind(logrank_row(lr0, "주 log-rank (보정 전, 1,815명)", 0, ev_main),
                 logrank_row(lr1, "보조 가중 log-rank, Peto-Peto (1,815명)", 1, ev_main))
  oe <- rbind(cbind(test = "log-rank rho=0", observed_expected(lr0, 0)),
              cbind(test = "weighted rho=1", observed_expected(lr1, 1)))
  stopifnot(sum(lr0$obs) == 1041, isTRUE(all.equal(sum(lr0$obs), sum(lr0$exp))))

  # 사후 6쌍은 전체 log-rank가 유의할 때만(분석계획서 8절)
  pairwise <- if (tests$p_value[1] < 0.05) pairwise_logrank(main) else
    data.frame(note = "전체 log-rank p >= 0.05: 사후 쌍 비교 시행하지 않음")

  crossing <- crossing_check(main, km)

  # 보조: 기본 적격 1,904명(보정변수 결측 포함). 주 분석과 분리해 보고한다.
  lr0_aux <- survdiff(Y, data = basic, rho = 0)
  lr1_aux <- survdiff(Y, data = basic, rho = 1)
  aux <- list(
    tests = rbind(logrank_row(lr0_aux, "보조: log-rank (기본 적격 1,904명)", 0, sum(basic$event)),
                  logrank_row(lr1_aux, "보조: 가중 log-rank rho=1 (기본 적격 1,904명)", 1,
                              sum(basic$event))),
    survival = km_at_times(km_aux, KM_TIMES),
    median = km_medians(km_aux))

  save(desc, "table1_characteristics_by_node_group")
  save(surv_tab, "km_survival_60_120")
  save(med_tab, "km_median_survival")
  save(risk, "km_number_at_risk")
  save(tests, "logrank_tests")
  save(oe, "logrank_observed_expected")
  save(pairwise, "logrank_pairwise_holm")
  save(crossing, "km_crossing_check")
  save(aux$tests, "aux_basic1904_logrank_tests")
  save(cbind(aux$survival, n_sample = 1904L), "aux_basic1904_km_survival_60_120")
  save(aux$median, "aux_basic1904_km_median_survival")

  plot_km(km, risk, file.path(fig, "fig1_km_by_node_group.png"), nrow(main),
          sum(main$event), "Kaplan-Meier overall survival by positive lymph node group")
  plot_km_ci(main, risk, file.path(fig, "fig2_km_ci_by_group.png"))
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))

  cat("\n== 기술통계 ==\n");            print(desc, row.names = FALSE)
  cat("\n== 60·120개월 생존확률 ==\n");  print(surv_tab, row.names = FALSE)
  cat("\n== 중앙생존기간 ==\n");         print(med_tab, row.names = FALSE)
  cat("\n== 위험집단 수 ==\n");          print(risk, row.names = FALSE)
  cat("\n== log-rank ==\n");             print(tests, row.names = FALSE); print(oe, row.names = FALSE)
  cat("\n== 사후 6쌍 (Holm) ==\n");      print(pairwise, row.names = FALSE)
  cat("\n== 곡선 교차 점검 ==\n");       print(crossing, row.names = FALSE)
  cat("\n== 보조 1,904명 ==\n");         print(aux$tests, row.names = FALSE)
  print(aux$survival, row.names = FALSE); print(aux$median, row.names = FALSE)
  cat("\n완료:", out, "\n")
  invisible(list(km = km, km_aux = km_aux, desc = desc, survival = surv_tab, median = med_tab,
                 risk = risk, tests = tests, oe = oe, pairwise = pairwise,
                 crossing = crossing, aux = aux, data = main))
}

youngah_km <- run_youngah_km(analysis_common, analysis_basic)
