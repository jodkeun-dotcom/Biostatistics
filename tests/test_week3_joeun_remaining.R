# 수치 구현 검증: Cox GVIF의 단위·기준군 불변성과 상호작용 대비·동일 표본.
source("R/10_joeun_remaining_checks.R")
r <- joeun_remaining
d <- r$data
f <- coxph(Surv(time_months, event) ~ node_group + I(age/10) + I(size_mm/10) + grade + er + pr + her2,
            data = d, ties = "efron", x = TRUE, model = TRUE)
g <- cox_gvif(f, "rescaled")
ref <- r$gvif[r$gvif$model == "M2", ]
stopifnot(isTRUE(all.equal(g$GVIF, ref$GVIF, tolerance = 1e-8)))
dr <- d
dr$node_group <- relevel(dr$node_group, "10+")
contrasts(dr$node_group) <- contr.treatment(levels(dr$node_group), base = 1)
fr <- coxph(Surv(time_months, event) ~ node_group + age + size_mm + grade + er + pr + her2,
             data = dr, ties = "efron", x = TRUE, model = TRUE)
gr <- cox_gvif(fr, "node_relevel")
stopifnot(isTRUE(all.equal(gr$GVIF, ref$GVIF, tolerance = 1e-8)),
          r$int_test$df == 3L, sum(r$cells$patients) == 1815L, sum(r$cells$deaths) == 1041L)
# ER 양성의 로그 HR은 기본 림프절 계수 + 해당 ER 상호작용 계수여야 한다.
b <- coef(r$interaction)
for (group in c("1-3", "4-9", "10+")) {
  nm <- paste0("node_group", group)
  pos <- r$er_hr[r$er_hr$er == "Positive" & r$er_hr$group == group, ]
  neg <- r$er_hr[r$er_hr$er == "Negative" & r$er_hr$group == group, ]
  stopifnot(abs(pos$log_HR-(b[nm]+b[paste0(nm, ":erPositive")])) < 1e-8,
            abs(neg$log_HR-b[nm]) < 1e-8)
}
# 행 순서를 바꾸고 외부 contrast 옵션을 변경해도 결과가 유지돼야 한다.
old <- options(contrasts = c("contr.sum", "contr.poly"))
alt <- tryCatch({
  data_alt <- analysis_common[rev(seq_len(nrow(analysis_common))), ]
  ref_alt <- run_joeun_cox(data_alt, metabric, tempfile("remaining-reference-"))
  run_joeun_remaining(data_alt, ref_alt, tempfile("remaining-order-"))
}, finally = options(old))
stopifnot(isTRUE(all.equal(coef(alt$interaction), coef(r$interaction), tolerance = 1e-8)),
          isTRUE(all.equal(vcov(alt$interaction), vcov(r$interaction), tolerance = 1e-8)),
          isTRUE(all.equal(alt$gvif$GVIF, r$gvif$GVIF, tolerance = 1e-8)))
# 리뷰 민감도: 60개월 고정 경계, 분할 시 사건·관측시간 보존, 같은 위험집단.
tr <- r$time_sensitivity
sp <- tr$split_data
stopifnot(length(unique(sp$patient_id)) == 1815L, sum(sp$event) == 1041L,
          all(sp$time_months[sp$period == 1] <= 60), all(sp$tstart[sp$period == 2] == 60),
          abs(sum(sp$time_months-sp$tstart)-sum(d$time_months)) < 1e-7,
          sum(tr$counts$deaths) == 1041L,
          isTRUE(all.equal(tr$tests$LR, alt$time_sensitivity$tests$LR, tolerance = 1e-8)),
          isTRUE(all.equal(tr$node_hr$HR, alt$time_sensitivity$node_hr$HR, tolerance = 1e-8)))
# 분할만 한 모형은 기존 M2 및 기존 상호작용 모형과 같은 계수·부분우도여야 한다.
stopifnot(isTRUE(all.equal(unname(coef(tr$bases$constant_split)),
                           unname(coef(joeun_cox$fits$M2)), tolerance = 1e-8)),
          isTRUE(all.equal(unname(coef(tr$interactions$constant_split)),
                           unname(coef(r$interaction)), tolerance = 1e-8)))
# 모든 기본 계수의 시간 변화를 허용하면 독립적인 구간별 적합의 부분우도 합과 같다.
period_fits <- lapply(1:2, function(k) coxph(
  Surv(tstart, time_months, event) ~ node_group + age + size_mm + grade + er + pr + her2,
  data = sp[sp$period == k, ], ties = "efron"))
stopifnot(abs(tail(tr$bases$all_60$loglik, 1)-
    sum(vapply(period_fits, function(f) tail(f$loglik, 1), numeric(1)))) < 1e-7)
# ER별 구간 HR·CI는 수동 계수 합 대신 독립적인 설계행렬 대비로 검산한다.
m <- tr$interactions$node_er_60
for (i in seq_len(nrow(tr$node_hr))) {
  z <- tr$node_hr[i, ]; k <- if (z$interval == "(0,60]") 1 else 2
  nd <- sp[rep(1, 2), ]
  nd$node_group <- factor(c("0", z$group), levels = levels(d$node_group))
  nd$er <- factor(rep(z$er, 2), levels = levels(d$er))
  nd$period <- k
  for (v in c("node_group", "grade", "er", "pr", "her2")) {
    nd[[v]] <- factor(as.character(nd[[v]]), levels = levels(d[[v]]))
  }
  X <- model.matrix(~ node_group + age + size_mm + grade + er + pr + her2, nd,
    contrasts.arg = m$contrasts[c("node_group", "grade", "er", "pr", "her2")])[, -1, drop=FALSE]
  for (j in seq_len(ncol(X))) nd[[paste0("late", j)]] <- X[, j]*(k == 2)
  mm <- model.matrix(delete.response(terms(m)), nd, contrasts.arg=m$contrasts, xlev=m$xlevels)
  a <- mm[2, names(coef(m))]-mm[1, names(coef(m))]
  stopifnot(abs(sum(a*coef(m))-z$log_HR) < 1e-8,
            abs(sqrt(drop(t(a)%*%vcov(m)%*%a))-z$se) < 1e-8)
}
# 각 중첩 비교의 자유도(상호작용 3, ER 시간 변화 1)는 결과 선택과 무관하다.
stopifnot(identical(tr$tests$df, c(3L,3L,3L,3L,1L)),
          all(r$checks$value[r$checks$check %in% c("same_ids", "M2_full_rank", "M3_full_rank",
                                                 "ER_reference_invariance")] == 1))
bad <- analysis_common
bad$event[1] <- NA_integer_
stopifnot(inherits(try(run_joeun_remaining(bad, joeun_cox, tempfile()), silent = TRUE), "try-error"))
bad <- analysis_common
bad$age[1] <- bad$age[1]+1
stopifnot(inherits(try(run_joeun_remaining(bad, joeun_cox, tempfile()), silent = TRUE), "try-error"))
for (file in list.files("results/week3/joeun_extra", pattern = "\\.csv$", full.names = TRUE)) {
  stopifnot(!any(readBin(file, "raw", file.info(file)$size) == as.raw(13)))
}
cat("PASS: GVIF unit/reference invariance, interaction contrasts, row/contrast invariance, reference-covariate mismatch rejected, fixed-60-month sensitivity and independent contrasts, LF\n")
