# =====================================================================
# [1주차] 영아 — METABRIC 원자료 품질 확인
#   1) 출처·원본 크기·SHA-256·Patient ID 중복 확인
#   2) 주요 변수별 결측 수·비율, 범위(연속형) / 수준별 빈도(범주형)
#   3) 전체 인원 → 생존정보 가용 → 림프절 가용 → 기본 보정변수 가용 인원
#   4) 이상값·주의 기록 목록
# 원본은 읽기만 하고 수정하지 않는다. 결측 대체·제외는 이 코드에서 하지 않는다.
# 실행: 저장소 최상위 폴더를 작업 폴더로 두고 source("R/01_youngah_data_quality.R")
# 패키지: base R만 사용 (SHA-256은 운영체제 명령으로 계산, 실패 시 NA)
# 한글 주석 때문에 파일 인코딩은 UTF-8. Windows R 4.1 이하에서는
#   source("R/01_youngah_data_quality.R", encoding = "UTF-8") 로 실행한다.
# =====================================================================

raw_path <- "data/raw/brca_metabric_clinical_data.tsv"
out_dir  <- "output/week1_youngah"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------
# 1. 원본 파일 정보와 불러오기
# ---------------------------------------------------------------------
file_bytes <- file.size(raw_path)

sha256 <- tryCatch({
  if (.Platform$OS.type == "windows") {
    x <- system2("certutil", c("-hashfile", shQuote(raw_path), "SHA256"), stdout = TRUE)
    tolower(gsub(" ", "", x[2]))
  } else {
    sub(" .*", "", system2("sha256sum", shQuote(raw_path), stdout = TRUE))
  }
}, error = function(e) NA_character_, warning = function(w) NA_character_)

metabric <- read.delim(
  raw_path, header = TRUE, sep = "\t", check.names = FALSE,
  stringsAsFactors = FALSE, na.strings = c("", "NA")
)

file_info <- data.frame(
  항목 = c("파일", "크기(bytes)", "SHA-256", "README 기재 SHA-256과 일치",
         "행 수", "열 수", "고유 Patient ID", "중복 Patient ID 행",
         "고유 Sample ID", "Number of Samples Per Patient 값", "Study ID 값"),
  값 = c(raw_path, file_bytes, sha256,
        identical(sha256, "bfa894af00c08907c19f1ab549c89d625981a31b4dd737a313e0a32caff237ee"),
        nrow(metabric), ncol(metabric),
        length(unique(metabric[["Patient ID"]])),
        sum(duplicated(metabric[["Patient ID"]])),
        length(unique(metabric[["Sample ID"]])),
        paste(unique(metabric[["Number of Samples Per Patient"]]), collapse = ","),
        paste(unique(metabric[["Study ID"]]), collapse = ","))
)
print(file_info, row.names = FALSE)
stopifnot(!anyDuplicated(metabric[["Patient ID"]]))

# ---------------------------------------------------------------------
# 2. 주요 변수별 결측·범위
# ---------------------------------------------------------------------
key_vars <- c(
  # 생존 결과
  "Overall Survival (Months)", "Overall Survival Status", "Patient's Vital Status",
  # 핵심 설명변수
  "Lymph nodes examined positive",
  # 기본 보정변수
  "Age at Diagnosis", "Tumor Size", "Neoplasm Histologic Grade",
  "ER Status", "PR Status", "HER2 Status",
  # 추가 검토 변수
  "Chemotherapy", "Hormone Therapy", "Inferred Menopausal State", "Cohort",
  # 중복 투입 주의 변수(기본 모형에 넣지 않음, 현황만 기록)
  "Nottingham prognostic index", "Tumor Stage"
)
role <- c(rep("생존 결과", 3), "핵심 설명변수", rep("기본 보정", 6),
          rep("추가 검토", 4), rep("중복 주의", 2))

n_all <- nrow(metabric)
summ_one <- function(v) {
  x <- metabric[[v]]
  n_na <- sum(is.na(x))
  if (is.numeric(x)) {
    q <- quantile(x, c(0, .25, .5, .75, 1), na.rm = TRUE)
    rng <- sprintf("최소 %s / Q1 %s / 중앙 %s / Q3 %s / 최대 %s",
                   round(q[1], 2), round(q[2], 2), round(q[3], 2),
                   round(q[4], 2), round(q[5], 2))
    type <- "연속/정수"
  } else {
    tb <- sort(table(x), decreasing = TRUE)
    rng <- paste0(names(tb), " ", as.integer(tb), collapse = "; ")
    type <- "범주"
  }
  data.frame(변수 = v, 자료형 = type, 결측수 = n_na,
             결측비율 = sprintf("%.1f%%", 100 * n_na / n_all),
             범위_또는_수준 = rng, check.names = FALSE)
}
missing_tab <- do.call(rbind, lapply(key_vars, summ_one))
missing_tab <- cbind(역할 = role, missing_tab)
print(missing_tab, row.names = FALSE, right = FALSE)
write.csv(missing_tab, file.path(out_dir, "table1_missing_range.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# 전체 39개 열 결측 현황(참고용)
all_missing <- data.frame(
  변수 = names(metabric),
  결측수 = vapply(metabric, function(x) sum(is.na(x)), integer(1)),
  row.names = NULL, check.names = FALSE
)
all_missing$결측비율 <- sprintf("%.1f%%", 100 * all_missing$결측수 / n_all)
write.csv(all_missing, file.path(out_dir, "table_all39_missing.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# ---------------------------------------------------------------------
# 3. 단계별 가용 인원 (제외 결정이 아니라 현황 확인)
# ---------------------------------------------------------------------
os_time   <- metabric[["Overall Survival (Months)"]]
os_status <- metabric[["Overall Survival Status"]]
ln        <- metabric[["Lymph nodes examined positive"]]
base_cov  <- c("Age at Diagnosis", "Tumor Size", "Neoplasm Histologic Grade",
               "ER Status", "PR Status", "HER2 Status")
add_cov   <- c("Chemotherapy", "Hormone Therapy", "Inferred Menopausal State", "Cohort")

has_surv   <- !is.na(os_time) & !is.na(os_status)
has_surv_p <- has_surv & os_time > 0                 # 시간 0 제외 시(조은 처리안 확정 전 참고)
has_ln     <- has_surv & !is.na(ln)
has_base   <- has_ln & complete.cases(metabric[, base_cov])
has_add    <- has_base & complete.cases(metabric[, add_cov])
dead       <- os_status == "1:DECEASED"

step <- list(
  "① 원본 전체"                              = rep(TRUE, n_all),
  "② 생존 시간·상태 모두 있음"                = has_surv,
  "②' ② 중 관측 시간 > 0"                     = has_surv_p,
  "③ ② + 양성 림프절 수 있음"                 = has_ln,
  "④ ③ + 기본 보정변수 6개 모두 있음"          = has_base,
  "⑤ ④ + 치료·폐경·Cohort 모두 있음"           = has_add
)
flow <- data.frame(
  단계 = names(step),
  인원 = vapply(step, sum, integer(1)),
  사망 = vapply(step, function(k) sum(k & dead, na.rm = TRUE), integer(1)),
  row.names = NULL, check.names = FALSE
)
flow$원본대비 <- sprintf("%.1f%%", 100 * flow$인원 / n_all)
print(flow, row.names = FALSE)
write.csv(flow, file.path(out_dir, "table2_available_n.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# 생존정보가 있는 사람 중 변수별 결측 (어느 변수가 인원을 줄이는지)
loss_in_surv <- data.frame(
  변수 = c("Lymph nodes examined positive", base_cov, add_cov),
  생존정보_가용자_중_결측 = vapply(c("Lymph nodes examined positive", base_cov, add_cov),
                         function(v) sum(is.na(metabric[[v]][has_surv])), integer(1)),
  row.names = NULL, check.names = FALSE
)
print(loss_in_surv, row.names = FALSE)

# 생존정보 결측과 Cohort의 관계
cohort_tab <- table(Cohort = metabric$Cohort,
                    생존정보 = ifelse(has_surv, "있음", "없음"), useNA = "ifany")
print(cohort_tab)
write.csv(as.data.frame.matrix(cohort_tab), file.path(out_dir, "table3_cohort_by_survival.csv"),
          fileEncoding = "UTF-8")

# 생존정보 결측과 Patient ID 접두어(MB- / MTS-T)의 관계
id_prefix <- sub("-.*", "", metabric[["Patient ID"]])
prefix_tab <- table(`ID 접두어` = id_prefix,
                    생존정보 = ifelse(has_surv, "있음", "없음"))
print(prefix_tab)
write.csv(as.data.frame.matrix(prefix_tab), file.path(out_dir, "table3b_idprefix_by_survival.csv"),
          fileEncoding = "UTF-8")

# ---------------------------------------------------------------------
# 4. 이상값·일관성 점검
# ---------------------------------------------------------------------
checks <- data.frame(
  점검 = c(
    "OS 시간 = 0",
    "OS 시간 < 0",
    "OS 시간 < 1개월(0 포함)",
    "OS 시간 > 300개월",
    "OS 시간·상태 중 하나만 결측",
    "OS 상태 DECEASED인데 Vital Status 결측",
    "OS 상태와 Vital Status 불일치(LIVING↔Died, DECEASED↔Living)",
    "양성 림프절 수 정수 아님",
    "양성 림프절 수 ≥ 10",
    "양성 림프절 수 ≥ 30",
    "Tumor Size > 100 (mm)",
    "진단 나이 < 30세",
    "ER IHC 열 철자 'Positve' 사용 행",
    "ER Status와 ER IHC 불일치 행"
  ),
  해당수 = c(
    sum(os_time == 0, na.rm = TRUE),
    sum(os_time < 0, na.rm = TRUE),
    sum(os_time < 1, na.rm = TRUE),
    sum(os_time > 300, na.rm = TRUE),
    sum(xor(is.na(os_time), is.na(os_status))),
    sum(os_status == "1:DECEASED" & is.na(metabric[["Patient's Vital Status"]]), na.rm = TRUE),
    sum((os_status == "0:LIVING" & grepl("^Died", metabric[["Patient's Vital Status"]])) |
        (os_status == "1:DECEASED" & metabric[["Patient's Vital Status"]] %in% "Living"), na.rm = TRUE),
    sum(!is.na(ln) & ln != round(ln)),
    sum(ln >= 10, na.rm = TRUE),
    sum(ln >= 30, na.rm = TRUE),
    sum(metabric[["Tumor Size"]] > 100, na.rm = TRUE),
    sum(metabric[["Age at Diagnosis"]] < 30, na.rm = TRUE),
    sum(metabric[["ER status measured by IHC"]] %in% "Positve"),
    sum((metabric[["ER Status"]] == "Positive" & metabric[["ER status measured by IHC"]] == "Negative") |
        (metabric[["ER Status"]] == "Negative" & metabric[["ER status measured by IHC"]] == "Positve"),
        na.rm = TRUE)
  ),
  check.names = FALSE
)
print(checks, row.names = FALSE)
write.csv(checks, file.path(out_dir, "table4_outlier_checks.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# 개별 확인이 필요한 환자 목록(조은·세은에게 전달)
flag_rows <- which(
  (os_time < 1 & !is.na(os_time)) |
  (os_status == "1:DECEASED" & is.na(metabric[["Patient's Vital Status"]])) |
  (metabric[["Tumor Size"]] > 100 & !is.na(metabric[["Tumor Size"]])) |
  (ln >= 30 & !is.na(ln))
)
flag_list <- metabric[flag_rows, c("Patient ID", "Overall Survival (Months)",
                                   "Overall Survival Status", "Patient's Vital Status",
                                   "Lymph nodes examined positive", "Tumor Size",
                                   "Age at Diagnosis")]
print(flag_list, row.names = FALSE)
write.csv(flag_list, file.path(out_dir, "table5_flagged_patients.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# 참고 분포(원값 확인용, 집단화는 조은 담당)
print(table(`양성 림프절 수` = cut(ln, c(-Inf, 0, 3, 9, Inf),
                                labels = c("0", "1-3", "4-9", "10+")), useNA = "ifany"))
print(table(`Neoplasm Histologic Grade` = metabric[["Neoplasm Histologic Grade"]], useNA = "ifany"))

cat("\n결과 저장 위치:", normalizePath(out_dir), "\n")
