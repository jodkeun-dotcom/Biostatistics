# 이슈 #19 영아: 수정 수업자료 분포 진단(PR #20)과 기존 Cox 진단의 관계, 추적 후반 불확실성.
# 결과를 본 뒤 추가한 탐색적 보조 분석이다. 주 모형(M2)·전처리·60개월 경계는 바꾸지 않는다.
# 실행: 저장소 최상위에서 Rscript R/12_youngah_tail_check.R
suppressPackageStartupMessages(library(survival))
source("R/04_prepare_common.R")

TAIL_GROUPS <- c("0", "1-3", "4-9", "10+")
TAIL_DISTS  <- c("exponential", "weibull", "lognormal", "loglogistic")
TAIL_TIMES  <- c(60, 120, 180, 240)
HR_TIMES    <- c(6, 12, 24, 36, 60, 90, 120, 180, 240)
TAIL_FORM   <- Surv(time_months, event) ~ node_group + age + size_mm + grade + er + pr + her2
TAIL_COLS   <- c("0" = "#1b9e77", "1-3" = "#d95f02", "4-9" = "#7570b3", "10+" = "#e7298a")
# 세은 PR #15·조은 PR #20과 같은 가상 조건. 실제 환자나 평균 표준화가 아니다.
TAIL_PROFILE <- list(age = 62, size_mm = 23, grade = "2", er = "Positive",
                     pr = "Positive", her2 = "Negative")

tail_write <- function(x, path) {
  con <- file(path, "wb"); on.exit(close(con))
  write.csv(x, con, row.names = FALSE, na = "")
}

tail_fit <- function(form, d, dist) withCallingHandlers(
  survreg(form, data = d, dist = dist, na.action = na.fail, x = TRUE, model = TRUE),
  warning = function(w) stop("survreg warning: ", conditionMessage(w), call. = FALSE))

# survreg 와이블(위치 lp, 척도 sigma)의 로그 위험함수:
# S(t) = exp(-(t / exp(lp))^(1/sigma)),  h(t) = (1/sigma) t^(1/sigma - 1) exp(-lp/sigma)
weibull_log_hazard <- function(t, lp, sigma) -log(sigma) + (1/sigma - 1) * log(t) - lp/sigma

prepare_tail_data <- function(data) {
  vars <- c("patient_id", "time_months", "event", "node_group", "age", "size_mm",
            "grade", "er", "pr", "her2")
  stopifnot(all(vars %in% names(data)), nrow(data) == 1815L, sum(data$event) == 1041L,
            !anyDuplicated(data$patient_id), all(complete.cases(data[vars])),
            all(data$time_months > 0), all(data$event %in% 0:1),
            identical(levels(data$node_group), TAIL_GROUPS))
  d <- data[vars]
  for (v in c("node_group", "grade", "er", "pr", "her2")) {
    d[[v]] <- factor(as.character(d[[v]]), levels = levels(data[[v]]))
    contrasts(d[[v]]) <- contr.treatment(levels(d[[v]]), base = 1)
  }
  rownames(d) <- d$patient_id
  d
}

# 1. 꼬리 불확실성: 집단별 KM(위험집단 수·95% CI)과 같은 집단 절편 모형(주변분포)의 S(t).
#    PR #20의 Q-Q·변환도와 같은 주변 적합이며, 보정 모형의 적합성 판정이 아니다.
km_vs_marginal <- function(d) {
  do.call(rbind, lapply(TAIL_GROUPS, function(g) {
    z <- d[d$node_group == g, ]
    last <- max(z$time_months)
    k <- survfit(Surv(time_months, event) ~ 1, data = z)
    s <- summary(k, times = TAIL_TIMES, extend = TRUE)
    fits <- setNames(lapply(TAIL_DISTS, function(n) tail_fit(Surv(time_months, event) ~ 1, z, n)),
                     TAIL_DISTS)
    do.call(rbind, lapply(seq_along(TAIL_TIMES), function(j) {
      t <- TAIL_TIMES[j]; inside <- t <= last
      do.call(rbind, lapply(TAIL_DISTS, function(n) {
        f <- fits[[n]]
        model_s <- 1 - psurvreg(t, coef(f)[1], f$scale, n)
        km <- if (inside) s$surv[j] else NA_real_
        lo <- if (inside) s$lower[j] else NA_real_
        hi <- if (inside) s$upper[j] else NA_real_
        data.frame(group = g, month = t, n_risk = s$n.risk[j], last_observed_month = last,
                   km_surv = km, km_lower95 = lo, km_upper95 = hi, model = n,
                   model_surv = if (inside) unname(model_s) else NA_real_,
                   model_minus_km = if (inside) unname(model_s) - km else NA_real_,
                   inside_km_ci = if (inside) unname(model_s >= lo & model_s <= hi) else NA,
                   note = if (!inside) "beyond last observed month; not reported"
                          else if (s$n.risk[j] < 10) "n_risk < 10" else "")
      }))
    }))
  }))
}

# 2. 와이블 집단별 sigma 모형이 함축하는 림프절 HR(t)와 Cox 60개월 구간 HR의 비교.
#    집단별 sigma에서는 HR이 시간과 공변량 조건에 따라 달라지므로 PR #15 가상 조건에서만 계산한다.
weibull_hr_curves <- function(d, times, n_draws = 4000, seed = 20261116) {
  common <- tail_fit(TAIL_FORM, d, "weibull")
  varying <- tail_fit(update(TAIL_FORM, . ~ . + strata(node_group)), d, "weibull")
  stopifnot(identical(names(varying$scale), TAIL_GROUPS),
            identical(colnames(common$x), colnames(varying$x)))
  nd <- d[rep(1, length(TAIL_GROUPS)), ]
  nd$node_group <- factor(TAIL_GROUPS, levels = TAIL_GROUPS)
  for (v in names(TAIL_PROFILE)) {
    nd[[v]] <- if (is.factor(d[[v]])) factor(rep(TAIL_PROFILE[[v]], nrow(nd)), levels = levels(d[[v]]))
               else rep(TAIL_PROFILE[[v]], nrow(nd))
  }
  for (v in c("node_group", "grade", "er", "pr", "her2"))
    contrasts(nd[[v]]) <- contr.treatment(levels(nd[[v]]), base = 1)
  X <- model.matrix(delete.response(terms(TAIL_FORM)), nd)
  stopifnot(identical(colnames(X), names(coef(varying))))
  theta <- c(coef(varying), log(varying$scale))
  V <- vcov(varying)
  stopifnot(length(theta) == nrow(V))
  # 고정 시드의 계수·log(scale) 다변량 정규 근사. 원자료 bootstrap이 아니다.
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
          else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
            rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
  set.seed(seed)
  draws <- sweep(matrix(rnorm(n_draws * length(theta)), n_draws) %*% chol(V), 2, theta, "+")
  p <- ncol(X)
  lp_hat <- drop(X %*% coef(varying)); lp_sim <- draws[, seq_len(p)] %*% t(X)
  sig_sim <- exp(draws[, p + seq_along(TAIL_GROUPS), drop = FALSE])
  last <- tapply(d$time_months, d$node_group, max)
  curves <- do.call(rbind, lapply(2:4, function(i) {
    g <- TAIL_GROUPS[i]
    do.call(rbind, lapply(times, function(t) {
      est <- weibull_log_hazard(t, lp_hat[i], varying$scale[i]) -
             weibull_log_hazard(t, lp_hat[1], varying$scale[1])
      sim <- weibull_log_hazard(t, lp_sim[, i], sig_sim[, i]) -
             weibull_log_hazard(t, lp_sim[, 1], sig_sim[, 1])
      ci <- quantile(sim, c(.025, .975), names = FALSE)
      inside <- t <= min(last[[g]], last[["0"]])
      data.frame(model = "weibull_group_sigma", group = g, reference = "0", month = t,
                 HR = if (inside) exp(unname(est)) else NA_real_,
                 lower95 = if (inside) exp(ci[1]) else NA_real_,
                 upper95 = if (inside) exp(ci[2]) else NA_real_,
                 note = if (inside) "" else "beyond last observed month; not reported")
    }))
  }))
  # 공통 sigma 와이블은 PH 모형: HR = exp(-beta/sigma)로 시간·공변량에 무관하다.
  b <- coef(common)[paste0("node_group", TAIL_GROUPS[-1])]
  const <- data.frame(model = "weibull_common_sigma", group = TAIL_GROUPS[-1], reference = "0",
                      month = NA_real_, HR = unname(exp(-b / common$scale)),
                      lower95 = NA_real_, upper95 = NA_real_, note = "constant by construction")
  list(common = common, varying = varying, profile = nd, X = X,
       table = rbind(const, curves), lp = lp_hat)
}

cox_interval_hr <- function(path = "results/week3/joeun/node_hr_by_interval.csv") {
  z <- read.csv(path)
  z <- z[z$model == "node_60", c("group", "interval", "HR", "lower95", "upper95")]
  stopifnot(nrow(z) == 6L)
  z$source <- "PR #13 Cox node_60 (all covariates, constant other effects)"
  z
}

plot_hr_curves <- function(hr, cox, d, file) {
  grid <- hr[hr$model == "weibull_group_sigma", ]
  km <- survfit(Surv(time_months, event) ~ node_group, data = d)
  st <- rep(TAIL_GROUPS, km$strata)
  png(file, width = 1500, height = 950, res = 150)
  on.exit(dev.off())
  par(mar = c(4.5, 4.8, 3, 1))
  plot(NA, xlim = c(0, 240), ylim = c(0.8, 12), log = "y", xaxt = "n",
       xlab = "Months since diagnosis", ylab = "Hazard ratio vs 0 nodes (log scale)",
       main = "Weibull with group-specific sigma vs Cox 60-month intervals")
  axis(1, at = seq(0, 240, 60))
  abline(h = 1, col = "grey50"); abline(v = 60, lty = 3, col = "grey60")
  for (g in TAIL_GROUPS[-1]) {
    z <- grid[grid$group == g & !is.na(grid$HR), ]
    # 해당 집단 위험집단이 10명 미만이 되는 시점 이후는 점선으로 구분한다.
    t10 <- min(c(km$time[st == g][km$n.risk[st == g] < 10], Inf))
    polygon(c(z$month, rev(z$month)), c(z$lower95, rev(z$upper95)),
            col = adjustcolor(TAIL_COLS[[g]], 0.15), border = NA)
    lines(z$month[z$month <= t10], z$HR[z$month <= t10], col = TAIL_COLS[[g]], lwd = 2.5)
    lines(z$month[z$month >= t10], z$HR[z$month >= t10], col = TAIL_COLS[[g]], lwd = 2.5, lty = 3)
    # Cox 구간 HR 선도 와이블 곡선과 같은 관측 범위(해당 집단·0개 집단의 마지막 관측)에서 끝낸다.
    cz <- cox[cox$group == g, ]
    stopifnot(identical(cz$interval, c("(0,60]", "(60,max]")))
    end <- min(240, max(d$time_months[d$node_group == g]), max(d$time_months[d$node_group == "0"]))
    segments(c(0, 60), cz$HR, c(60, end), cz$HR, col = TAIL_COLS[[g]], lwd = 2, lty = 2)
  }
  legend("topright", bty = "n", cex = .85,
         legend = c(paste(TAIL_GROUPS[-1], "nodes"), "solid: Weibull HR(t), 95% band",
                    "dotted: group n.risk < 10", "dashed: Cox node_60 (PR #13)"),
         col = c(TAIL_COLS[-1], "black", "black", "black"),
         lty = c(1, 1, 1, 1, 3, 2), lwd = c(2.5, 2.5, 2.5, 2.5, 2.5, 2))
  mtext("Profile: 62 y, 23 mm, grade 2, ER+/PR+/HER2- (hypothetical; same as PR #15)",
        side = 3, line = 0.2, cex = .75)
}

run_youngah_tail_check <- function(data, output_dir = ".", make_plots = TRUE) {
  d <- prepare_tail_data(data)
  out <- file.path(output_dir, "results", "lecture_update", "youngah")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  tail_tab <- km_vs_marginal(d)
  hr <- weibull_hr_curves(d, HR_TIMES)
  cox <- cox_interval_hr()
  # 그림용 촘촘한 격자(같은 시드·같은 모형). 0개월 근처는 사망이 드물어 와이블 HR(t)가
  # 모형 형태로만 커지므로 6개월부터 그린다.
  grid <- weibull_hr_curves(d, seq(6, 240, 3))$table
  if (make_plots) plot_hr_curves(grid, cox, d, file.path(out, "weibull_hr_vs_cox.png"))
  tail_write(tail_tab, file.path(out, "tail_km_vs_models.csv"))
  tail_write(hr$table, file.path(out, "weibull_group_hr.csv"))
  tail_write(cox, file.path(out, "cox_node60_reference.csv"))
  capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
  invisible(list(data = d, tail = tail_tab, hr = hr, cox = cox, grid = grid))
}

youngah_tail <- run_youngah_tail_check(analysis_common)
cat("PASS: same 1815 patients; KM tail vs marginal AFT; Weibull group-sigma HR(t) vs Cox node_60\n")
