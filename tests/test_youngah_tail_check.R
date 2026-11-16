# 이슈 #19 영아 꼬리 불확실성·와이블 HR(t) 검산. 저장소 최상위에서 Rscript tests/test_youngah_tail_check.R
# 결과의 유의 여부를 통과 조건으로 쓰지 않는다.
source("R/12_youngah_tail_check.R")
r <- youngah_tail
d <- r$data

# 1. KM 값·위험집단 수가 survfit과 같고, 마지막 관측 이후는 보고하지 않는다.
stopifnot(nrow(r$tail) == length(TAIL_GROUPS) * length(TAIL_TIMES) * length(TAIL_DISTS))
for (g in TAIL_GROUPS) {
  z <- d[d$node_group == g, ]
  s <- summary(survfit(Surv(time_months, event) ~ 1, data = z), times = TAIL_TIMES, extend = TRUE)
  for (j in seq_along(TAIL_TIMES)) {
    rows <- r$tail[r$tail$group == g & r$tail$month == TAIL_TIMES[j], ]
    stopifnot(all(rows$n_risk == s$n.risk[j]))
    if (TAIL_TIMES[j] <= max(z$time_months)) {
      stopifnot(all(abs(rows$km_surv - s$surv[j]) < 1e-12),
                all(abs(rows$km_lower95 - s$lower[j]) < 1e-12))
    } else stopifnot(all(is.na(rows$km_surv)), all(is.na(rows$model_surv)))
  }
}

# 2. 주변 절편 모형의 S(t)를 기본 분포함수로 독립 계산한다.
for (g in TAIL_GROUPS) for (n in TAIL_DISTS) {
  z <- d[d$node_group == g, ]
  f <- survreg(Surv(time_months, event) ~ 1, data = z, dist = n)
  mu <- unname(coef(f)); sg <- f$scale
  rows <- r$tail[r$tail$group == g & r$tail$model == n & !is.na(r$tail$model_surv), ]
  t <- rows$month
  s_manual <- switch(n,
    exponential = pexp(t, rate = exp(-mu), lower.tail = FALSE),
    weibull     = pweibull(t, shape = 1/sg, scale = exp(mu), lower.tail = FALSE),
    lognormal   = plnorm(t, meanlog = mu, sdlog = sg, lower.tail = FALSE),
    loglogistic = plogis(log(t), location = mu, scale = sg, lower.tail = FALSE))
  stopifnot(max(abs(rows$model_surv - s_manual)) < 1e-10,
            identical(rows$inside_km_ci, rows$model_surv >= rows$km_lower95 &
                                         rows$model_surv <= rows$km_upper95))
}

# 3. 공통 sigma 와이블은 PH: HR = exp(-beta/sigma)가 시간에 무관하다.
cm <- r$hr$common
b <- coef(cm)[paste0("node_group", TAIL_GROUPS[-1])]
const <- r$hr$table[r$hr$table$model == "weibull_common_sigma", ]
stopifnot(max(abs(const$HR - exp(-b / cm$scale))) < 1e-12)
lp_c <- drop(r$hr$X %*% coef(cm))
for (t in c(6, 60, 180)) for (i in 2:4) {
  lhr <- weibull_log_hazard(t, lp_c[i], cm$scale) - weibull_log_hazard(t, lp_c[1], cm$scale)
  stopifnot(abs(exp(lhr) - const$HR[i - 1]) < 1e-10)
}

# 4. 집단별 sigma HR(t)는 h = f/S(dweibull·pweibull)의 비와 같다.
vm <- r$hr$varying
lp_v <- drop(r$hr$X %*% coef(vm))
haz <- function(t, lp, sg) dweibull(t, 1/sg, exp(lp)) / pweibull(t, 1/sg, exp(lp), lower.tail = FALSE)
cur <- r$hr$table[r$hr$table$model == "weibull_group_sigma" & !is.na(r$hr$table$HR), ]
for (k in seq_len(nrow(cur))) {
  i <- match(cur$group[k], TAIL_GROUPS); t <- cur$month[k]
  manual <- haz(t, lp_v[i], vm$scale[i]) / haz(t, lp_v[1], vm$scale[1])
  stopifnot(abs(cur$HR[k] - manual) / manual < 1e-8,
            cur$lower95[k] <= cur$HR[k], cur$upper95[k] >= cur$HR[k])
}
# 5. 공통 sigma 대 집단별 sigma LR(df=3)이 PR #20의 scale 민감도(12.8843)와 같다.
lr <- 2 * (vm$loglik[2] - cm$loglik[2])
stopifnot(abs(lr - 12.8843218598904) < 1e-6, length(vm$scale) == 4L)

# 6. Cox 비교값은 PR #13 node_60 CSV를 그대로 읽는다.
stopifnot(nrow(r$cox) == 6L,
          isTRUE(all.equal(r$cox$HR[r$cox$group == "4-9"], c(2.87617898786483, 1.44031721485662))))

# 7. 행 순서·전역 contrast 옵션 불변성, 난수 상태 보존.
set.seed(1); before <- .Random.seed
old <- options(contrasts = c("contr.sum", "contr.poly"))
alt <- tryCatch(run_youngah_tail_check(analysis_common[rev(seq_len(nrow(analysis_common))), ],
                                       tempfile("tail-order-"), make_plots = FALSE),
                finally = options(old))
stopifnot(identical(.Random.seed, before),
          isTRUE(all.equal(alt$tail$model_surv, r$tail$model_surv, tolerance = 1e-8)),
          isTRUE(all.equal(alt$hr$table$HR, r$hr$table$HR, tolerance = 1e-8)),
          isTRUE(all.equal(alt$hr$table$lower95, r$hr$table$lower95, tolerance = 1e-6)))

# 8. 잘못된 입력은 거부하고, CSV는 LF로 저장한다.
bad <- analysis_common; bad$event[1] <- NA_integer_
stopifnot(inherits(try(run_youngah_tail_check(bad, tempfile(), FALSE), silent = TRUE), "try-error"))
for (f in list.files("results/lecture_update/youngah", pattern = "[.]csv$", full.names = TRUE))
  stopifnot(!any(readBin(f, "raw", file.info(f)$size) == as.raw(13)))

cat("PASS: KM tail vs survfit, closed-form marginal S(t), Weibull PH/group-sigma HR(t), LR = PR #20, row/contrast invariance, LF\n")
