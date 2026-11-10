# =====================================================================
# [1주차] 영아 — METABRIC 원자료 품질 확인
#   1) 출처·원본 크기·SHA-256·Patient ID 중복 확인
#   2) 주요 변수별 결측 수·비율, 범위(연속형) / 수준별 빈도(범주형)
#   3) 전체 인원 → 생존정보 가용 → 림프절 가용 → 기본 보정변수 가용 인원
#   4) 이상값·주의 기록 목록
#   5) 서로 다른 ID로 같은 환자가 들어 있을 가능성(중복 의심 쌍) 기록
# 원본은 읽기만 하고 수정하지 않는다. 결측 대체·제외는 이 코드에서 하지 않는다.
# 실행: 저장소 최상위 폴더를 작업 폴더로 두고 source("R/01_youngah_data_quality.R")
# 패키지: base R만 사용 (SHA-256은 운영체제 명령으로 계산, 실패 시 NA)
# 한글 주석 때문에 파일 인코딩은 UTF-8. Windows R 4.1 이하에서는
#   source("R/01_youngah_data_quality.R", encoding = "UTF-8") 로 실행한다.
# =====================================================================

raw_path <- "data/raw/brca_metabric_clinical_data.tsv"
out_dir  <- "results/week1"            # 팀 공통 결과 폴더(조은 PR #6·세은 PR #4와 통일)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
save_csv <- function(x, name) {         # 파일명 앞에 youngah_를 붙여 팀원 결과와 구분
  write.csv(x, file.path(out_dir, paste0("youngah_", name, ".csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
}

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
save_csv(file_info, "table0_file_info")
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

# 숫자로 저장돼 있지만 범주형인 변수: 사분위수 대신 수준별 빈도(수준 순서)로 요약
coded_cat <- c("Neoplasm Histologic Grade", "Tumor Stage", "Cohort")

n_all <- nrow(metabric)
summ_one <- function(v) {
  x <- metabric[[v]]
  n_na <- sum(is.na(x))
  if (v %in% coded_cat) {
    tb <- table(x)
    rng <- paste0(names(tb), " ", as.integer(tb), collapse = "; ")
    type <- "범주(숫자 코드)"
  } else if (is.numeric(x)) {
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
save_csv(missing_tab, "table1_missing_range")

# 전체 39개 열 결측 현황(참고용)
all_missing <- data.frame(
  변수 = names(metabric),
  결측수 = vapply(metabric, function(x) sum(is.na(x)), integer(1)),
  row.names = NULL, check.names = FALSE
)
all_missing$결측비율 <- sprintf("%.1f%%", 100 * all_missing$결측수 / n_all)
save_csv(all_missing, "table_all39_missing")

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
save_csv(flow, "table2_available_n")

# 생존정보가 있는 사람 중 변수별 결측 (어느 변수가 인원을 줄이는지)
# Tumor Stage·NPI는 기본 모형에 넣지 않지만 세은 변수 사전과 표기를 맞추려고 함께 기록
loss_vars <- c("Lymph nodes examined positive", base_cov, add_cov,
               "Nottingham prognostic index", "Tumor Stage")
loss_in_surv <- data.frame(
  변수 = loss_vars,
  전체_결측 = vapply(loss_vars, function(v) sum(is.na(metabric[[v]])), integer(1)),
  생존정보_가용자_중_결측 = vapply(loss_vars,
                         function(v) sum(is.na(metabric[[v]][has_surv])), integer(1)),
  row.names = NULL, check.names = FALSE
)
print(loss_in_surv, row.names = FALSE)
save_csv(loss_in_surv, "table2b_missing_in_survival")

# 교차표를 행 이름 없이 저장한다(첫 열에 행 구분을 따로 둔다; NA는 "결측"으로 표기).
cross_df <- function(tab, row_name) {
  m <- as.data.frame.matrix(tab)
  labels <- dimnames(tab)[[1]]            # rownames(m)는 X1·NA.처럼 바뀌므로 원래 이름 사용
  labels[is.na(labels)] <- "결측"
  out <- data.frame(labels, m, row.names = NULL, check.names = FALSE)
  names(out)[1] <- row_name
  out
}
survival_label <- factor(ifelse(has_surv, "있음", "없음"), levels = c("있음", "없음"))
# 실제 ID 접두어 그대로 표기: "MB-0000" → "MB", "MTS-T0000" → "MTS-T"
id_prefix <- ifelse(grepl("^MTS-T", metabric[["Patient ID"]]), "MTS-T",
                    sub("-.*", "", metabric[["Patient ID"]]))
stopifnot(all(id_prefix %in% c("MB", "MTS-T")))
cohort_label <- ifelse(is.na(metabric$Cohort), "결측", as.character(metabric$Cohort))

# 생존정보 결측과 Cohort의 관계
cohort_tab <- table(Cohort = metabric$Cohort, 생존정보 = survival_label, useNA = "ifany")
print(cohort_tab)
save_csv(cross_df(cohort_tab, "Cohort"), "table3_cohort_by_survival")

# 생존정보 결측과 Patient ID 접두어(MB- / MTS-T)의 관계
prefix_tab <- table(`ID 접두어` = id_prefix, 생존정보 = survival_label)
print(prefix_tab)
save_csv(cross_df(prefix_tab, "ID 접두어"), "table3b_idprefix_by_survival")

# Cohort × ID 접두어별 생존정보: Cohort 1의 결측이 MTS-T 때문인지 확인
cohort_prefix <- as.data.frame(table(cohort_label, id_prefix, survival_label),
                               stringsAsFactors = FALSE)
names(cohort_prefix) <- c("Cohort", "ID 접두어", "생존정보", "인원")
cohort_prefix <- cohort_prefix[cohort_prefix$인원 > 0, , drop = FALSE]
cohort_prefix <- cohort_prefix[order(cohort_prefix[[1]], cohort_prefix[[2]],
                                     cohort_prefix[[3]]), ]
print(cohort_prefix, row.names = FALSE)
save_csv(cohort_prefix, "table3c_cohort_idprefix_survival")

# 생존정보 결측 528명 = MTS-T 전원 + MB 4명(모두 Cohort 1)인지 확인
mb_no_surv <- id_prefix == "MB" & !has_surv
stopifnot(all(!has_surv[id_prefix == "MTS-T"]), sum(mb_no_surv) == 4L,
          all(metabric$Cohort[mb_no_surv] %in% 1))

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
save_csv(checks, "table4_outlier_checks")

# 개별 확인이 필요한 환자 목록(조은·세은에게 전달)
flag_rules <- list(
  "OS 시간 < 1개월"                  = os_time < 1 & !is.na(os_time),
  "DECEASED인데 Vital Status 결측"    = os_status %in% "1:DECEASED" &
                                       is.na(metabric[["Patient's Vital Status"]]),
  "Tumor Size > 100"                 = metabric[["Tumor Size"]] > 100 &
                                       !is.na(metabric[["Tumor Size"]]),
  "양성 림프절 수 ≥ 30"               = ln >= 30 & !is.na(ln),
  "MB 환자인데 생존정보 결측"          = mb_no_surv
)
flag_mat  <- do.call(cbind, flag_rules)
flag_rows <- which(rowSums(flag_mat) > 0)
flag_list <- metabric[flag_rows, c("Patient ID", "Cohort", "Overall Survival (Months)",
                                   "Overall Survival Status", "Patient's Vital Status",
                                   "Lymph nodes examined positive", "Tumor Size",
                                   "Neoplasm Histologic Grade", "Age at Diagnosis")]
flag_list$확인_사유 <- apply(flag_mat[flag_rows, , drop = FALSE], 1,
                         function(k) paste(names(flag_rules)[k], collapse = "; "))
print(flag_list, row.names = FALSE)
save_csv(flag_list, "table5_flagged_patients")

# ---------------------------------------------------------------------
# 5. 중복 의심: 같은 환자가 서로 다른 Patient ID로 들어 있는가
#    Patient ID는 2,509개 모두 다르지만, 아래 7개 값이 모두 비결측이고 완전히 같은
#    기록 쌍은 같은 환자일 가능성이 있다. 접두어 조합(MB–MTS-T, MB–MB 등)을 구분해
#    기록한다. 같은 환자로 확정하지 않으며, 값을 옮기거나 합치거나 환자 수를
#    다시 세지 않는다(추정 연결이므로 기록만 한다).
# ---------------------------------------------------------------------
dup_keys <- c("Age at Diagnosis", "Tumor Size", "Neoplasm Histologic Grade", "ER Status",
              "Nottingham prognostic index", "Relapse Free Status (Months)",
              "Relapse Free Status")
dup_src <- data.frame(
  ID         = metabric[["Patient ID"]],
  접두어     = id_prefix,
  Cohort     = metabric$Cohort,
  생존정보   = ifelse(has_surv, "있음", "없음"),
  양성림프절 = ln,
  분석표본   = has_base,
  metabric[dup_keys], check.names = FALSE
)[complete.cases(metabric[dup_keys]), ]
dup_pairs <- merge(dup_src, dup_src, by = dup_keys, suffixes = c("_1", "_2"))
dup_pairs <- dup_pairs[dup_pairs$ID_1 < dup_pairs$ID_2, , drop = FALSE]   # 자기 자신·역순 제거
dup_tab <- data.frame(
  유형           = paste(dup_pairs$접두어_1, dup_pairs$접두어_2, sep = "–"),
  ID_1           = dup_pairs$ID_1,
  ID_2           = dup_pairs$ID_2,
  진단나이       = dup_pairs[["Age at Diagnosis"]],
  종양크기       = dup_pairs[["Tumor Size"]],
  등급           = dup_pairs[["Neoplasm Histologic Grade"]],
  NPI            = dup_pairs[["Nottingham prognostic index"]],
  무재발_개월    = dup_pairs[["Relapse Free Status (Months)"]],
  Cohort_1       = dup_pairs$Cohort_1,
  Cohort_2       = dup_pairs$Cohort_2,
  생존정보_1     = dup_pairs$생존정보_1,
  생존정보_2     = dup_pairs$생존정보_2,
  양성림프절_1   = dup_pairs$양성림프절_1,
  양성림프절_2   = dup_pairs$양성림프절_2,
  분석표본_포함  = dup_pairs$분석표본_1 | dup_pairs$분석표본_2,
  check.names = FALSE
)
dup_tab <- dup_tab[order(dup_tab$유형, dup_tab$ID_1), , drop = FALSE]
cat("\n== 중복 의심 쌍(7개 값 완전 일치) ==\n")
print(table(유형 = dup_tab$유형))
print(dup_tab, row.names = FALSE)
save_csv(dup_tab, "table6_possible_duplicates")
# 현재 분석 표본(④)에 중복 의심 기록이 하나도 없는지 확인
stopifnot(!any(dup_tab$분석표본_포함))

# 참고 분포(원값 확인용, 집단화는 조은 담당)
print(table(`양성 림프절 수` = cut(ln, c(-Inf, 0, 3, 9, Inf),
                                labels = c("0", "1-3", "4-9", "10+")), useNA = "ifany"))
print(table(`Neoplasm Histologic Grade` = metabric[["Neoplasm Histologic Grade"]], useNA = "ifany"))

cat("\n결과 저장 위치:", normalizePath(out_dir), "(youngah_*.csv)\n")
