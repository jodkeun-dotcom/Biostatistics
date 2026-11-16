# =============================================================================
# 전체 분석 순서 실행 (3주차 최종 통합: 조은, 담당별 교차 검토)
# - 저장소 최상위 폴더에서: Rscript R/run_all.R
# - 각 단계를 새 R 프로세스(Rscript)로 실행한다. 앞 단계 객체에 의존하지 않고
#   단계마다 공통 전처리(01~04)부터 다시 만들기 때문에, 순서가 바뀌거나
#   이전 세션의 객체가 남아 있어도 결과가 달라지지 않는다.
# - 새 분석 스크립트를 추가하면 아래 steps에 한 줄 추가한다.
#   제출용 실행에서는 필수 파일이 하나라도 없으면 분석 시작 전에 중단한다.
# =============================================================================

steps <- list(
  list(who = "조은",  what = "공통 전처리 01~04",        file = "R/04_prepare_common.R"),
  list(who = "공동",  what = "1주차 전처리 테스트",       file = "tests/test_week1_preprocessing.R"),
  list(who = "공동",  what = "공통 전처리 테스트",        file = "tests/test_common_preprocessing.R"),
  list(who = "영아",  what = "기술통계·KM·log-rank",      file = "R/06_youngah_km_logrank.R"),
  list(who = "세은",  what = "지수·와이블 모수모형",       file = "R/05_seeun_parametric_models.R"),
  list(who = "조은",  what = "다변량 Cox·가설검정",        file = "R/05_joeun_cox.R"),
  list(who = "공동",  what = "2주차 KM 테스트",            file = "tests/test_week2_km.R"),
  list(who = "공동",  what = "2주차 Cox 테스트",           file = "tests/test_week2_cox.R"),
  # 3주차
  list(who = "조은",  what = "PH 진단·60개월 시간 효과",   file = "R/07_joeun_cox_time_effects.R"),
  list(who = "공동",  what = "3주차 시간 효과 테스트",      file = "tests/test_week3_cox_time_effects.R"),
  list(who = "조은",  what = "동일 표본 M2·M3 비교",        file = "R/08_joeun_compare_M2_M3.R"),
  list(who = "영아",  what = "Cox M2 진단(PH·함수 형태·영향력)", file = "R/09_youngah_cox_diagnostics.R"),
  list(who = "공동",  what = "3주차 진단 테스트",          file = "tests/test_week3_youngah_diagnostics.R"),
  list(who = "조은",  what = "공선성·중복 정보·림프절×ER 상호작용", file = "R/10_joeun_remaining_checks.R"),
  list(who = "공동",  what = "3주차 조은 추가 분석 테스트",  file = "tests/test_week3_joeun_remaining.R"),
  list(who = "세은",  what = "모수모형 검증·환자 조건 생존 추정", file = "R/08_seeun_week3_parametric_checks.R"),
  # 수정 수업자료 반영 보조 분석 (PR #20, 결과 확인 후 추가한 탐색적 분석)
  list(who = "조은",  what = "네 분포 AFT 비교·분포 진단",   file = "R/11_lecture_parametric_extension.R"),
  list(who = "공동",  what = "수업자료 보완 테스트",         file = "tests/test_lecture_extension.R"),
  # PR #21: 기존 60개월 Cox 결과(9단계)를 읽는 탐색적 보조 분석
  list(who = "영아",  what = "후반 불확실성·와이블 HR(t) 비교", file = "R/12_youngah_tail_check.R"),
  list(who = "공동",  what = "후반 불확실성·HR(t) 검증",       file = "tests/test_youngah_tail_check.R")
)
# 분석 순서는 수업 흐름(KM → log-rank → 지수·와이블 → Cox)을 따른다.
# 파일 번호는 작성 순서이므로 실행 순서와 다를 수 있다.

required_files <- vapply(steps, function(s) s$file, character(1))
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("필수 분석·테스트 파일이 없습니다. 최신 저장소 전체를 확인하세요: ",
       paste(missing_files, collapse = ", "))
}

if (!file.exists("data/raw/brca_metabric_clinical_data.tsv")) {
  stop("저장소 최상위 폴더에서 실행하세요 (data/raw/ 원본을 찾지 못함).")
}
rscript <- file.path(R.home("bin"), "Rscript")
log_dir <- file.path("results", "run_logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

status <- data.frame(step = seq_along(steps), who = NA_character_, what = NA_character_,
                     file = NA_character_, result = NA_character_, seconds = NA_real_)
for (i in seq_along(steps)) {
  s <- steps[[i]]
  status[i, c("who", "what", "file")] <- c(s$who, s$what, s$file)
  cat(sprintf("[%d] %s — %s: %s 실행 중...\n", i, s$who, s$what, s$file))
  log_file <- file.path(log_dir, paste0(sprintf("step%02d__", i), tools::file_path_sans_ext(basename(s$file)), ".log"))
  t0 <- Sys.time()
  code <- system2(rscript, s$file, stdout = log_file, stderr = log_file)
  status$seconds[i] <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  status$result[i] <- if (identical(code, 0L)) "성공" else paste0("실패(종료 코드 ", code, ")")
  if (!identical(code, 0L)) {
    print(status[seq_len(i), ], row.names = FALSE)
    stop("단계 ", i, " 실패: 로그 ", log_file, " 를 확인하세요.")
  }
}
cat("\n== 실행 요약 ==\n")
print(status, row.names = FALSE)
cat("단계별 로그:", log_dir, "\n")
