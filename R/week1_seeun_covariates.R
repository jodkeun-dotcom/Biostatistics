# =============================================================================
# 1주차 · 세은 — 보정변수 코딩·단위·범주·결측 확인
# - 원본 TSV는 수정하지 않는다. 이 스크립트는 확인만 하고 결과를 output/에 저장한다.
# - 저장소 최상위 폴더를 작업 폴더로 두고 실행: Rscript R/week1_seeun_covariates.R
# - 최종 분석 대상·제외 기준은 팀 회의(조은 공통 전처리)에서 확정한다.
# =============================================================================

raw_path <- "data/raw/brca_metabric_clinical_data.tsv"
out_dir  <- "results/week1"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

metabric <- read.delim(raw_path, header = TRUE, sep = "\t", check.names = FALSE,
                       stringsAsFactors = FALSE, na.strings = c("", "NA"))
stopifnot(nrow(metabric) == 2509, !anyDuplicated(metabric[["Patient ID"]]))

# 생존정보 가용 여부 (사건 코딩은 조은 담당; 여기서는 표본 구분용으로만 사용)
has_os <- !is.na(metabric[["Overall Survival Status"]]) &
          !is.na(metabric[["Overall Survival (Months)"]])

# -----------------------------------------------------------------------------
# 1. 확인 대상 변수
# -----------------------------------------------------------------------------
num_vars <- c("Age at Diagnosis", "Tumor Size")
cat_vars <- c("Neoplasm Histologic Grade", "ER Status", "PR Status", "HER2 Status",
              "Chemotherapy", "Hormone Therapy", "Inferred Menopausal State", "Cohort")
# 비교용(사용하지 않을 후보): 측정 방법이 다른 중복 변수
dup_vars <- c("ER status measured by IHC", "HER2 status measured by SNP6")

missing_row <- function(v) {
  x <- metabric[[v]]
  data.frame(variable = v, class = class(x)[1],
             n_missing_all = sum(is.na(x)),
             pct_missing_all = round(100 * mean(is.na(x)), 1),
             n_missing_os = sum(is.na(x[has_os])),
             pct_missing_os = round(100 * mean(is.na(x[has_os])), 1))
}
missing_tab <- do.call(rbind, lapply(c(num_vars, cat_vars, dup_vars), missing_row))
cat("\n== 결측 현황 (전체 2,509명 / 생존정보 가용", sum(has_os), "명) ==\n")
print(missing_tab, row.names = FALSE)
write.csv(missing_tab, file.path(out_dir, "covariate_missing.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 2. 숫자형 변수: 단위와 범위
#    - Age at Diagnosis: 진단 시 나이(년, 소수점 포함)
#    - Tumor Size: 종양 최대 직경(mm). 1~182 mm, 상위 1% 80 mm 초과 → 오류값이 아닌
#      큰 종양으로 보고 삭제하지 않는다. 오른쪽 꼬리가 길어 모형에서 형태 확인 필요.
# -----------------------------------------------------------------------------
num_summary <- do.call(rbind, lapply(num_vars, function(v) {
  x <- metabric[[v]][has_os]
  q <- quantile(x, c(0, .01, .25, .5, .75, .99, 1), na.rm = TRUE)
  data.frame(variable = v, t(round(q, 2)), mean = round(mean(x, na.rm = TRUE), 2),
             check.names = FALSE)
}))
cat("\n== 숫자형 변수 분포 (생존정보 가용자) ==\n")
print(num_summary, row.names = FALSE)
write.csv(num_summary, file.path(out_dir, "covariate_numeric_summary.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 3. 범주형 변수: 범주·빈도 (생존정보 가용자)
# -----------------------------------------------------------------------------
cat("\n== 범주형 변수 빈도 (생존정보 가용자) ==\n")
cat_freq <- do.call(rbind, lapply(cat_vars, function(v) {
  tb <- table(metabric[[v]][has_os], useNA = "ifany")
  data.frame(variable = v, level = ifelse(is.na(names(tb)), "<NA>", names(tb)),
             n = as.integer(tb))
}))
print(cat_freq, row.names = FALSE)
write.csv(cat_freq, file.path(out_dir, "covariate_categorical_freq.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 4. 중복·구조 점검
# -----------------------------------------------------------------------------
cat("\n== (a) 결측이 같은 환자에게 몰려 있는가: PR 결측 vs 생존정보 결측 ==\n")
print(table(PR_missing = is.na(metabric[["PR Status"]]), OS_available = has_os))

cat("\n== (b) Cohort별 생존정보 가용 여부 — Cohort 6~9는 생존정보가 전혀 없음 ==\n")
print(table(Cohort = metabric$Cohort, OS_available = has_os, useNA = "ifany"))

cat("\n== (c) 추정 폐경 상태 vs 진단 나이 50세 기준 ==\n")
print(table(Menopause = metabric[["Inferred Menopausal State"]],
            Age_ge_50 = metabric[["Age at Diagnosis"]] >= 50, useNA = "ifany"))
cat("→ 나이 50세 기준으로 결정되는 변수로 보임. 나이와 함께 넣으면 중복 정보.\n")

cat("\n== (d) ER Status vs ER(IHC) 일치 ==\n")
print(table(ER_Status = metabric[["ER Status"]],
            ER_IHC = metabric[["ER status measured by IHC"]], useNA = "ifany"))

cat("\n== (e) HER2 Status vs HER2(SNP6) ==\n")
print(table(HER2_Status = metabric[["HER2 Status"]],
            HER2_SNP6 = metabric[["HER2 status measured by SNP6"]], useNA = "ifany"))

cat("\n== (f) 나이 결측 11명 = Cohort 결측 11명인가 ==\n")
print(table(Age_missing = is.na(metabric[["Age at Diagnosis"]]),
            Cohort_missing = is.na(metabric$Cohort)))

cat("\n== (g) 원본 오타: ER(IHC)의 양성 값은 'Positve'로 기록됨 ==\n")
print(unique(metabric[["ER status measured by IHC"]]))

cat("\n== (h) Tumor Stage 결측 (전체 / 생존가용) — 림프절 정보 포함이라 사용하지 않음 ==\n")
cat(sum(is.na(metabric[["Tumor Stage"]])), "/", sum(is.na(metabric[["Tumor Stage"]][has_os])), "\n")

cat("\n== (i) 림프절 집단별 항암치료 비율(%) — 기술 통계 (매개효과 근거로 해석하지 않음) ==\n")
node_grp <- cut(metabric[["Lymph nodes examined positive"]], c(-1, 0, 3, 9, Inf),
                labels = c("0", "1-3", "4-9", "10+"))
chemo_by_node <- round(100 * prop.table(table(node_grp[has_os],
                                              metabric$Chemotherapy[has_os]), 1), 1)
print(chemo_by_node)
write.csv(as.data.frame.matrix(chemo_by_node),
          file.path(out_dir, "covariate_chemo_by_node.csv"))

# -----------------------------------------------------------------------------
# 5. 분석용 코딩 제안 (원본 미변경, 확인용 객체)
#    - 기준 수준: 등급 1, ER/PR/HER2 Negative, 치료 NO
#    - ER/PR/HER2는 범주형이므로 로그변환하지 않는다.
#    - 등급은 순서형이지만 범주 3개로 두고 더미 처리(선형성 가정 회피)
# -----------------------------------------------------------------------------
cov_df <- data.frame(
  patient_id = metabric[["Patient ID"]],
  age        = metabric[["Age at Diagnosis"]],
  size_mm    = metabric[["Tumor Size"]],
  grade      = factor(metabric[["Neoplasm Histologic Grade"]], levels = 1:3),
  er         = factor(metabric[["ER Status"]],   levels = c("Negative", "Positive")),
  pr         = factor(metabric[["PR Status"]],   levels = c("Negative", "Positive")),
  her2       = factor(metabric[["HER2 Status"]], levels = c("Negative", "Positive")),
  chemo      = factor(metabric[["Chemotherapy"]],    levels = c("NO", "YES")),
  hormone    = factor(metabric[["Hormone Therapy"]], levels = c("NO", "YES")),
  menopause  = factor(metabric[["Inferred Menopausal State"]], levels = c("Pre", "Post")),
  cohort     = factor(metabric$Cohort),
  has_os     = has_os
)
# 코딩 손실 확인: factor 변환 뒤 새로 생긴 NA가 없어야 함
src <- c(grade = "Neoplasm Histologic Grade", er = "ER Status", pr = "PR Status",
         her2 = "HER2 Status", chemo = "Chemotherapy", hormone = "Hormone Therapy",
         menopause = "Inferred Menopausal State")
lost <- sapply(names(src), function(k) sum(is.na(cov_df[[k]])) - sum(is.na(metabric[[src[[k]]]])))
cat("\n== factor 변환으로 새로 생긴 NA (모두 0이어야 함) ==\n"); print(lost)
stopifnot(all(lost == 0))

base_vars <- c("age", "size_mm", "grade", "er", "pr", "her2")
cc_base <- has_os & complete.cases(cov_df[base_vars])
cc_trt  <- cc_base & complete.cases(cov_df[c("chemo", "hormone")])
cat("\n== 보정변수 가용 인원 ==\n")
avail <- data.frame(
  set = c("전체 원본", "생존정보 가용", "+ 기본 보정변수(나이·크기·등급·ER/PR/HER2) 완전",
          "+ 치료 변수(항암·호르몬) 완전",
          "기본 보정변수 완전 + 림프절 수 있음 (조은 전처리와 맞출 기준값)"),
  n = c(nrow(cov_df), sum(has_os), sum(cc_base), sum(cc_trt),
        sum(cc_base & !is.na(metabric[["Lymph nodes examined positive"]]))))
print(avail, row.names = FALSE)
write.csv(avail, file.path(out_dir, "covariate_availability.csv"), row.names = FALSE)

cat("\n완료: 결과표는", out_dir, "에 저장됨\n")
