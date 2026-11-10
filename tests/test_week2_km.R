# 영아 2주차 KM·log-rank 검증. 저장소 최상위에서 Rscript tests/test_week2_km.R
source("R/06_youngah_km_logrank.R")
r <- youngah_km
d <- r$data

# 1. 표본·사건 수와 집단 순서
stopifnot(nrow(d) == 1815L, sum(d$event) == 1041L,
          identical(r$survival$node_group[r$survival$month == 60], GROUPS),
          all(r$tests$n == 1815L), all(r$tests$events == 1041L), all(r$tests$df == 3L),
          identical(as.integer(r$risk$month_0), as.integer(table(d$node_group))))

# 2. KM 생존확률을 곱셈 극한 공식으로 직접 계산해 survfit 결과와 대조
manual_km <- function(time, event, t) {
  s <- 1
  for (u in sort(unique(time[event == 1L & time <= t]))) {
    s <- s * (1 - sum(time == u & event == 1L) / sum(time >= u))
  }
  s
}
for (g in GROUPS) for (t in KM_TIMES) {
  x <- d[d$node_group == g, ]
  row <- r$survival[r$survival$node_group == g & r$survival$month == t, ]
  stopifnot(isTRUE(all.equal(row$survival, manual_km(x$time_months, x$event, t))),
            row$n_risk == sum(x$time_months >= t),
            row$lower95 < row$survival, row$survival < row$upper95)
}

# 3. log-rank: 관측 사망 합 = 기대 사망 합 = 1,041, O/E 순서
oe0 <- r$oe[r$oe$test == "log-rank rho=0", ]
stopifnot(sum(oe0$observed) == 1041, isTRUE(all.equal(sum(oe0$expected), 1041)),
          identical(oe0$node_group, GROUPS))

# 4. 사후 6쌍: 전체 검정이 유의할 때만, Holm 보정을 직접 계산해 대조
if (r$tests$p_value[1] < 0.05) {
  p <- r$pairwise$p_raw
  k <- length(p); o <- order(p)
  holm <- numeric(k); holm[o] <- pmin(1, cummax((k - seq_len(k) + 1) * p[o]))
  stopifnot(nrow(r$pairwise) == 6L, isTRUE(all.equal(r$pairwise$p_holm, holm)),
            all(r$pairwise$p_holm >= r$pairwise$p_raw))
}

# 5. 중앙생존기간 미도달·추적 부족 시점 처리 (가상 자료)
toy <- data.frame(time_months = c(5, 10, 20, 30, 40, 50), event = c(1L, 0L, 0L, 0L, 0L, 0L),
                  node_group = factor(rep("0", 6), levels = GROUPS))
toy_km <- survfit(Surv(time_months, event) ~ node_group, data = toy)
toy_med <- km_medians(toy_km)
toy_at <- km_at_times(toy_km, c(30, 60))
stopifnot(is.na(toy_med$median_months), toy_med$median_report == "미도달",
          toy_med$ci_report == "추정 불가",
          is.na(toy_at$survival[toy_at$month == 60]),
          toy_at$note[toy_at$month == 60] == "추정 불가(추적 부족)",
          !is.na(toy_at$survival[toy_at$month == 30]))

# 6. 보조 1,904명은 주 표본을 포함하고 결과를 따로 저장
stopifnot(all(r$aux$tests$n == 1904L), all(r$aux$tests$events == 1104L),
          all(d[["Patient ID"]] %in% analysis_basic[["Patient ID"]]))

cat("PASS: sample/events, manual KM at 60·120, log-rank O=E totals, Holm, 미도달·추적 부족 처리, 보조 표본\n")
