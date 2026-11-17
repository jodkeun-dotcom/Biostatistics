# 제출 파일 목록 — 코드·데이터·출처·실행 안내 (세은)

- 정리일: 2026-11-17. [제출 자료 정리 이슈 #27](https://github.com/jodkeun-dotcom/Biostatistics/issues/27) 세은 담당.
- 대조 기준: main `1bb457db14ec3b59d34900eea6c793b8c454f760`. 아래 목록은 `git ls-files` 결과와 대조했다. 7절 공동 확인은 PR #28·#29·#30 병합 후 main `ab1c0f3` 기준이다.
- **문서 작업만 했다.** 코드·데이터·결과는 바꾸지 않았고, 전체 분석도 다시 실행하지 않았다. 실행 근거는 기존 20단계 통합과 병합 후 main 재실행 기록 E를 쓴다(5절).
- 표·그림 목록은 영아 담당 [제출 표·그림 목록](SUBMISSION_TABLES_FIGURES.md), 해석·변수 정의는 조은 담당 [최종 해석 안내](FINAL_INTERPRETATION_GUIDE.md)다. 여기서는 다시 쓰지 않는다.

## 1. 데이터와 출처

| 파일 | 구분 | 확인 내용 |
|---|---|---|
| `data/raw/brca_metabric_clinical_data.tsv` | **외부 원자료, 수정 금지** | 2,509행·39열, 747,984 bytes, SHA-256 `bfa894af00c08907c19f1ab549c89d625981a31b4dd737a313e0a32caff237ee` (이번 정리에서 macOS `shasum`으로 다시 확인) |
| [`data/README.md`](../data/README.md) | 출처·변수 안내 | cBioPortal `brca_metabric` 연구 페이지, DataHub 배포 저장소, Curtis 등(2012) 원 연구 링크와 인용·이용 조건 안내 |
| `.gitattributes` | 원본 보존 설정 | `data/raw/*.tsv -text -eol`로 줄바꿈 변환 없이 바이트 그대로 보존 |

- R 패키지 내장자료가 아니라 외부 공개자료다.
- 원본에는 결측 대체·제외·변환을 하지 않는다. 모든 가공은 코드 실행 때 새로 만든다.

## 2. 코드

### 2-1. 20단계 통합 실행에 포함 (`R/run_all.R`)

| 구분 | 파일 |
|---|---|
| 실행 진입점 | `R/run_all.R` |
| 공통 전처리 | `R/01_prepare_os_time.R`, `R/02_prepare_os_event.R`, `R/03_prepare_nodes_and_eligibility.R`, `R/04_prepare_common.R` (04가 01~03을 차례로 실행) |
| 분석 | `R/05_joeun_cox.R`, `R/05_seeun_parametric_models.R`, `R/06_youngah_km_logrank.R`, `R/07_joeun_cox_time_effects.R`, `R/08_joeun_compare_M2_M3.R`, `R/08_seeun_week3_parametric_checks.R`, `R/09_youngah_cox_diagnostics.R`, `R/10_joeun_remaining_checks.R`, `R/11_lecture_parametric_extension.R`, `R/12_youngah_tail_check.R` |
| 테스트 | `tests/test_week1_preprocessing.R`, `tests/test_common_preprocessing.R`, `tests/test_week2_km.R`, `tests/test_week2_cox.R`, `tests/test_week3_cox_time_effects.R`, `tests/test_week3_youngah_diagnostics.R`, `tests/test_week3_joeun_remaining.R`, `tests/test_lecture_extension.R`, `tests/test_youngah_tail_check.R` |

`run_all.R`에 적힌 20단계의 파일이 main에 모두 있는 것을 확인했다. 단계 순서와 결과 폴더는 [실행 안내](RUN_GUIDE.md) 2절 표와 같다.

### 2-2. 20단계에 포함하지 않는 1주차 확인 코드

| 파일 | 내용 | 비고 |
|---|---|---|
| `R/01_youngah_data_quality.R` | 원자료 품질·결측·중복 의심 확인 | 결과는 `results/week1/youngah_table*.csv`, 요약은 [`reports/week1_youngah_data_check.md`](../reports/week1_youngah_data_check.md) |
| `R/week1_seeun_covariates.R` | 보정변수 코딩·단위·결측 확인 | 결과는 `results/week1/covariate_*.csv`. 파일 머리 주석의 "output/에 저장"은 옛 표현이고 실제 저장 위치는 `results/week1/`이다 |

두 파일은 전처리 기준을 정하기 전의 확인용이라 최종 분석 결과에 쓰이지 않는다. 검증된 내용은 공통 전처리 01~04에 반영됐다([공통 전처리 기록](../results/week1/COMMON_PREPROCESSING.md)). 제출본에는 1주차 확인 근거로 넣되, 최종 결과를 다시 만들 때는 실행하지 않아도 된다.

## 3. 실행 안내

| 항목 | 내용 | 근거 |
|---|---|---|
| 실행 명령 | 저장소 최상위 폴더에서 `Rscript R/run_all.R` | [RUN_GUIDE](RUN_GUIDE.md) 2절 |
| 작업 경로 | 모든 경로는 저장소 최상위 기준 상대 경로. Windows는 `C:\work\Biostatistics`처럼 짧은 경로 권장(260자 제한) | RUN_GUIDE 1절 |
| R·패키지 | R 4.x, **`survival` 하나만 필요**. 확인 버전: macOS R 4.6.1·survival 3.8-12, Windows R 4.5.3·survival 3.8-6. 나머지는 base R(`tools::` 포함) | RUN_GUIDE 1절. 코드 전체에서 `library()`는 `survival`뿐임을 확인 |
| 인코딩 | UTF-8 로케일. Windows R 4.1 이하는 `source(..., encoding = "UTF-8")` | RUN_GUIDE 1절 |
| 실행 후 확인 | 20단계 모두 "성공", 원본 SHA-256 일치, `git diff`로 차이 원인 구분 | RUN_GUIDE 3절 |
| 단계별 안내 | 공통 전처리 변수·제외 기준 | [`R/README.md`](../R/README.md) |

## 4. 저장소에 올리는 것과 실행으로 만드는 것

| 구분 | 위치 | Git |
|---|---|---|
| 원자료 | `data/raw/` | 포함 (수정 금지) |
| 코드·테스트 | `R/`, `tests/` | 포함 |
| 분석 결과(CSV·PNG·`sessionInfo.txt`) | `results/week1/`, `results/week2/`, `results/week3/`, `results/lecture_update/` | 포함. 각 스크립트가 생성하는 파일만 실행 때 다시 만들어진다 |
| 결과 README·최종 통합 검증 기록 | 각 결과 폴더의 `README.md`·`*.md`, `results/final_integration/csv_comparison.csv` | 포함. **실행으로 생성되지 않는 보존 문서**다 |
| 중간 자료(RDS) | `data/processed/` | **제외** (`.gitignore`, 실행 때 생성) |
| 행별 확인표 | `results/week1/os_time_issues.csv`, `os_event_issues.csv`, `eligibility_issues.csv` | **제외** (`.gitignore`, 실행 때 생성) |
| 단계별 실행 로그 | `results/run_logs/` | **제외** (`.gitignore`, 실행 때 생성) |

- 실행하면 스크립트가 만드는 분석 결과 파일을 덮어쓴다. 다시 실행한 뒤 `git diff`에 차이가 보이면, RUN_GUIDE 3절 표처럼 실제 수치·설정이 유지되는지 대조한 뒤 원인을 판단한다. 예를 들어 `sessionInfo.txt`, PNG 바이트, CSV 마지막 자릿수, Windows CRLF 차이는 대조 결과 수치가 같을 때만 계산 차이가 아닌 것으로 본다.
- 문서: `README.md`, `reports/week1_youngah_data_check.md`(1주차 품질 확인), `notes/week1_seeun/`의 `hypotheses.md`·`literature_review.md`·`variable_dictionary.md`(가설·문헌·변수 사전), `docs/`의 아래 9개.
  - 계획·실행: `analysis_plan.md`, `RUN_GUIDE.md`, `FINAL_INTEGRATION.md`
  - 해석·제출 목록: `FINAL_INTERPRETATION_GUIDE.md`, `model_interpretation_for_report.md`, `SUBMISSION_FILES_CODE_DATA.md`, `SUBMISSION_TABLES_FIGURES.md`
  - 검토 이력: `lecture_update_review.md`(수업자료 대조), `week2_cross_review_checklist.md`(2주차 교차 검토)
- `results/week3/seeun/SLIDES_DRAFT_SEEUN.md`는 슬라이드 내용 메모다. 분석 결과가 아니므로 최종 제출 포함 여부는 PPT 작업 때 함께 정한다.

## 5. 기존 실행 검증 근거

| 기록 | 내용 | 링크 |
|---|---|---|
| 20단계 통합 | PR #22. 필수 파일 누락 시 실행 전 중단 | [FINAL_INTEGRATION.md](FINAL_INTEGRATION.md) |
| macOS·Windows 교차 재현 | PR #20 기준 양쪽 실행 | [Windows](https://github.com/jodkeun-dotcom/Biostatistics/pull/20#issuecomment-6907147358), [macOS](https://github.com/jodkeun-dotcom/Biostatistics/pull/20#issuecomment-6908477383) |
| 병합 후 main 재실행 E | main `74f7a13`, 20단계 모두 성공(실패·건너뜀 0). 분석 CSV 115개 중 102개 완전 동일, 13개는 Windows 파일 마지막 자릿수 차이(최대 7.85×10⁻¹³) | [SEEUN_WEEK3.md 5절](../results/week3/seeun/SEEUN_WEEK3.md), PR #23 |

E 이후 main에 병합된 PR #24·#25·#28·#30은 문서만, PR #26은 영아 KM 그림 2의 표시(범례·위험집단 수)만 바꿨다. PR #26은 영아가 Windows에서 해당 스크립트와 `tests/test_week2_km.R`을 실행해 PASS를 확인했고 결과 CSV는 바뀌지 않았다. 그래서 이번 정리에서는 전체 분석을 다시 실행하지 않았다.

## 6. 확인 체크

- [x] 원자료·출처·변수 안내 파일 목록과 원본 SHA-256·크기 일치 확인.
- [x] 20단계 코드·테스트 파일이 main에 모두 있고 RUN_GUIDE 단계표와 일치.
- [x] 패키지(`survival`)·작업 경로·실행 명령·인코딩이 실행 안내에 있음.
- [x] 원본 보존(`.gitattributes`)과 자동 생성·Git 제외 파일(`.gitignore`) 구분.
- [x] 영아·조은 목록과 합쳐 누락·중복·잘못된 경로 확인(이슈 #27 공동 항목, 7절).

## 7. 세 목록 공동 확인 — 2026-11-17

기준: main `ab1c0f3`(PR #28·#29·#30 병합 후). 세 문서([최종 해석 안내](FINAL_INTERPRETATION_GUIDE.md), 이 문서, [표·그림 목록](SUBMISSION_TABLES_FIGURES.md))를 합쳐 확인했다. 문서만 확인했고 분석은 재실행하지 않았다.

| 확인 | 결과 |
|---|---|
| 상대 링크 | 세 문서의 저장소 상대 링크가 모두 실제 파일로 열린다. 누락 없음 |
| 본문에 적은 파일 경로 | 백틱으로 적은 `R/`·`tests/`·`data/`·`results/`·`docs/` 경로가 모두 있다. 예외는 Git 제외 파일(4절)과 표·그림 목록의 코드 약칭 `R/07`(실제 파일 `R/07_joeun_cox_time_effects.R`)뿐이다 |
| 누락 | `R/`·`tests/`·`data/`·`docs/`·`notes/`·`reports/`의 Git 추적 파일이 세 문서 중 하나에 모두 나온다. `results/`의 PNG 16개는 모두 표·그림 목록에 있다. 이번에 `docs/` 9개와 `notes/` 3개를 4절에 파일 이름으로 적어 폴더 단위로만 나오던 문서를 보완했다 |
| 중복·충돌 | 같은 파일을 여러 문서에서 언급할 때 역할이 겹치지 않는다(코드·데이터는 이 문서, 표·그림은 영아 목록, 정의·해석은 조은 안내). 표본 1,815명·사망 1,041명, 집단 순서 0 / 1–3 / 4–9 / 10+, 기준군 0개 표기가 세 문서에서 같다 |
| CSV 수 | `results/`의 분석 CSV 115개 = 표·그림 목록 3-3절의 86개(`week1/`·`final_integration/` 제외) + `results/week1/` 29개. 병합 후 재실행 E의 115개와 같다 |

문제가 될 누락·중복·잘못된 경로는 없었다. 실제 PPT 반영·발표 연습·최종 교차 검토는 [이슈 #3](https://github.com/jodkeun-dotcom/Biostatistics/issues/3)에서 별도로 진행한다.
