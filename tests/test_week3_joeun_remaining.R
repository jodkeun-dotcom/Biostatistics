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
bad <- analysis_common
bad$event[1] <- NA_integer_
stopifnot(inherits(try(run_joeun_remaining(bad, joeun_cox, tempfile()), silent = TRUE), "try-error"))
bad <- analysis_common
bad$age[1] <- bad$age[1]+1
stopifnot(inherits(try(run_joeun_remaining(bad, joeun_cox, tempfile()), silent = TRUE), "try-error"))
for (file in list.files("results/week3/joeun_extra", pattern = "\\.csv$", full.names = TRUE)) {
  stopifnot(!any(readBin(file, "raw", file.info(file)$size) == as.raw(13)))
}
cat("PASS: GVIF unit/reference invariance, interaction contrasts, row/contrast invariance, reference-covariate mismatch rejected, LF\n")
