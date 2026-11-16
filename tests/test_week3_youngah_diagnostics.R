# 영아 3주차 Cox 진단 검증. 저장소 최상위에서 Rscript tests/test_week3_youngah_diagnostics.R
source("R/09_youngah_cox_diagnostics.R")
r <- youngah_diag
d <- r$data

# 1. 진단 대상 모형이 조은 PR #9의 M2와 같은지 (같은 표본·계수·PH 검정)
joeun_hr <- read.csv("results/week2/joeun/cox_hr.csv")
joeun_hr <- joeun_hr[joeun_hr$model == "M2", ]
stopifnot(r$m2$n == 1815L, r$m2$nevent == 1041L,
          identical(joeun_hr$term, names(coef(r$m2))),
          isTRUE(all.equal(joeun_hr$coefficient, unname(coef(r$m2)), tolerance = 1e-8)))
joeun_ph <- read.csv("results/week2/joeun/cox_ph_screen.csv")
joeun_ph <- joeun_ph[joeun_ph$model == "M2", ]
km_terms <- r$ph[r$ph$transform == "km", ]
stopifnot(isTRUE(all.equal(joeun_ph$p_value[match(km_terms$variable, joeun_ph$variable)],
                           km_terms$p_value, tolerance = 1e-6)),
          identical(km_terms$df[km_terms$variable == "node_group"], 3))

# 2. Martingale 잔차의 합은 0 (Cox 부분우도 점수 방정식의 성질)
stopifnot(abs(sum(resid(r$m2, type = "martingale"))) < 1e-8,
          all(r$form$df == 1L), all(r$form$p_value > 0 & r$form$p_value < 1))

# 3. dfbetas: 차원, 근사값과 정확한 한 명 제외 재적합의 일치(상위 환자)
se <- sqrt(diag(vcov(r$m2)))
stopifnot(identical(dim(r$dfb), c(1815L, 10L)))
for (i in seq_len(nrow(r$top))) {
  idx <- r$top_idx[i]
  exact <- coef(r$m2) - coef(fit_cox(M2_FORM, d[-idx, ]))   # 포함했을 때의 계수 변화
  approx <- r$dfb[idx, ] * se
  k <- which.max(abs(r$dfb[idx, NODE_TRM]))
  term <- NODE_TRM[k]
  stopifnot(sign(exact[term]) == sign(approx[term]),
            abs(approx[term] - exact[term]) / abs(exact[term]) < 0.25)
}
loo1 <- r$loo[r$loo$patient_id == r$top$patient_id[1], ]
ref1 <- exp(coef(fit_cox(M2_FORM, d[d$patient_id != r$top$patient_id[1], ]))[NODE_TRM])
stopifnot(isTRUE(all.equal(loo1$HR_without, unname(ref1), tolerance = 1e-10)))

# 4. 행 순서·전역 contrast 옵션에 대한 불변성
old <- options(contrasts = c("contr.sum", "contr.poly"))
alt <- tryCatch(run_youngah_diagnostics(analysis_common[rev(seq_len(nrow(analysis_common))), ],
                                        tempfile("diag-order-"), make_plots = FALSE),
                finally = options(old))
stopifnot(isTRUE(all.equal(coef(alt$m2), coef(r$m2), tolerance = 1e-8)),
          isTRUE(all.equal(alt$ph$p_value, r$ph$p_value, tolerance = 1e-6)),
          identical(alt$top$patient_id, r$top$patient_id))

# 5. 함수 형태 민감도: 나이 2차 모형의 PH 검정은 나이 전체 2-df 공동 검정이고,
#    poly(raw) 항은 age + I(age^2)와 같은 모형이어야 한다(조은 PR #16 리뷰).
fs <- r$form_sens
stopifnot(all(fs$PH_df_age[fs$model %in% c("M2", "log_size")] == 1),
          all(fs$PH_df_age[fs$model %in% c("age_quadratic", "age_quadratic_log_size")] == 2))
m_poly <- fit_cox(update(M2_FORM, as.formula(paste(". ~ . - age +", AGE_Q))), d)
m_sq   <- fit_cox(update(M2_FORM, . ~ . + I(age^2)), d)
stopifnot(isTRUE(all.equal(m_poly$loglik, m_sq$loglik, tolerance = 1e-10)),
          isTRUE(all.equal(unname(coef(m_poly)[NODE_TRM]), unname(coef(m_sq)[NODE_TRM]),
                           tolerance = 1e-8)))

# 6. 결과 CSV는 LF로 저장
for (f in list.files("results/week3/youngah", pattern = "\\.csv$", full.names = TRUE)) {
  bytes <- readBin(f, "raw", file.info(f)$size)
  stopifnot(!any(bytes == as.raw(13)))
}

cat("PASS: M2 matches Joeun, martingale sum 0, dfbetas vs exact leave-one-out, row/contrast invariance, LF CSV\n")
