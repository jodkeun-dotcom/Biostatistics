# Biostatistics — METABRIC 유방암 생존분석

정보통계학과 영아·조은·세은의 생물통계 팀 프로젝트입니다.

## 현재 상태·읽기 시작점 — 2026-11-17

**[최종 해석·변수 정의 안내](docs/FINAL_INTERPRETATION_GUIDE.md)**에서 시간·사건·집단·공통 표본·주 검정·보조 분석·해석 한계를 확인할 수 있습니다. 영아의 KM·log-rank, 세은의 모수모형을 포함한 **담당별 결과는 안내 문서 2절 표**에서 바로 찾을 수 있습니다. 분석·진단·민감도·20단계 통합·기존 재현 검증과 PR #24/#25 문구 반영은 완료했습니다. 잔여 PH 위반과 관찰자료 한계는 유지합니다.

아래 주차별 기록은 당시 작업을 보존한 것입니다. PPT 실제 반영·발표·제출물 공동 검토는 분석 완료와 구분하며, PPT/발표를 제외한 제출 준비는 [이슈 #27](https://github.com/jodkeun-dotcom/Biostatistics/issues/27)에서 확인합니다. 이번 안내 갱신은 문서 작업이며 최신 main을 새로 전체 실행한 기록이 아닙니다.

## 연구 주제

**양성 림프절 수에 따른 유방암 진단 후 사망까지의 시간 분석: METABRIC 공개 임상자료를 이용한 생존분석**

유방암 최초 진단부터 사망까지의 시간을 결과로 하여 양성 림프절 수에 따라 전체생존이 어떻게 달라지는지 분석합니다. 마지막 추적 시점까지 생존한 환자는 중도절단으로 처리합니다. 개인의 정확한 사망 시점을 예측하는 연구는 아닙니다.

## 데이터와 변수

- 데이터: cBioPortal의 METABRIC 외부 공개 임상자료. R 패키지 내장자료를 사용하지 않습니다.
- 원본: [brca_metabric_clinical_data.tsv](data/raw/brca_metabric_clinical_data.tsv), 2,509명·39개 열.
- [출처·변수 설명·원본 확인 정보](data/README.md)

| 구분 | 변수 및 정의 |
|---|---|
| 관측시간 | `Overall Survival (Months)`: 진단부터 사망 또는 마지막 추적까지의 개월 수 |
| 사건 | `Overall Survival Status`: `1:DECEASED` → 사망 1, `0:LIVING` → 중도절단 0 |
| 핵심 설명변수 | `Lymph nodes examined positive`: 양성 림프절 수 |
| 기본 보정변수 | 진단 나이·종양 크기·조직학적 등급·ER/PR/HER2 상태 |
| 추가 분석 변수 | 항암·호르몬치료 여부 등 사전 합의한 변수 |

사건의 결측·미확인 값을 0으로 바꾸지 않습니다. 림프절 개수는 0개·1~3개·4~9개·10개 이상으로 비교하되, 이 집단을 N0~N3 병기와 동일하게 해석하지 않습니다. 공통 완전사례 분석 표본은 1,815명(사망 1,041명·중도절단 774명)이며, 기본 적격 1,904명의 보조 KM과 구분합니다.

## 분석 흐름과 사전 계획

[최종 분석계획서](docs/analysis_plan.md)에 연구 질문·가설·모형·진단·다중비교 기준을 정리했습니다. 교수님 수업자료의 흐름에 따라 진행합니다.

1. 시간·사건·설명변수 정의 및 전처리
2. Kaplan–Meier 생존함수·생존확률·중앙생존기간 추정
3. log-rank 검정으로 림프절 집단 비교
4. 지수·와이블 모형 적합 및 분포 가정·AIC 비교
5. Cox 비례위험모형과 전체·변수별 가설검정
6. 비례위험 가정·영향력 관측치·연속변수 함수 형태 점검
7. 결과 해석과 관찰자료의 한계 정리

위 흐름의 분석·가설검정·진단·추가 보완 결과는 산출·교차 검토 완료했습니다. 사전 계획과 결과 확인 후 추가한 탐색적 분석은 [최종 해석·변수 정의 안내](docs/FINAL_INTERPRETATION_GUIDE.md)에서 구분합니다. 계획서 자체를 결과에 맞춰 소급 수정하지 않습니다.

## 1주차 전처리 완료 기록

조은의 1주차 작업: **생존시간·사건·림프절 집단·제외 처리안 및 영아·세은 확인 내용을 반영한 공통 전처리 코드 통합**.

| 확인 항목 | 결과 |
|---|---:|
| 전체 기록 | 2,509 |
| 숫자형 관측시간 있음 | 1,981 |
| 원래 결측 | 528 |
| 숫자 변환 실패 | 0 |
| 양수 시간 | 1,980 |
| 0개월 | 1 |
| 음수 시간 | 0 |
| 관측시간 범위 | 0~355.2개월 |

0개월 기록과 결측 행은 삭제하지 않았으며 원본 열도 보존했습니다. 사건 코딩은 사망 1,144명→1·중도절단 837명→0·결측 528명→NA로 검증했습니다. 미확인 상태는 0명이며, 미확인 값이 들어와도 NA로 유지합니다. 림프절 집단 생성과 기본 적격 기준을 구현했습니다. 원본을 보존하고 시간 > 0, 사건 확인, 림프절 정보 유효 조건을 적용하면 1,904명(사망 1,104명·중도절단 800명)이 남습니다. 영아·세은의 확인을 합쳐 나이·종양 크기·등급·ER/PR/HER2·치료까지 완전한 공통 표본 1,815명(사망 1,041명·중도절단 774명)을 생성했습니다.

## 실행 방법

R을 설치하고 저장소를 내려받은 뒤, 저장소 최상위 폴더를 작업 폴더로 설정합니다. 현재 전처리 코드는 추가 패키지 없이 실행됩니다.

```r
source("R/01_prepare_os_time.R")
str(metabric$time_months)
summary(metabric$time_months)

# 시간 정리부터 사건 코딩까지 실행
source("R/02_prepare_os_event.R")
table(metabric$event, useNA = "ifany")

# 림프절 집단 생성과 기본 적격 자료까지 실행
source("R/03_prepare_nodes_and_eligibility.R")
table(analysis_basic$node_group)

# 보정변수까지 포함한 팀 공통 표본
source("R/04_prepare_common.R")
table(analysis_common$node_group)
```

터미널에서는 다음 명령을 사용합니다.

```sh
Rscript R/04_prepare_common.R
```

[전처리 코드 상세 안내](R/README.md)를 참고하세요. 실행하면 중간 RDS, 검증 집계표, 행별 확인표가 생성됩니다.

## 폴더 안내

| 경로 | 내용 |
|---|---|
| `data/raw/` | 변경하지 않는 공통 원본 |
| `data/README.md` | 데이터 출처와 변수 정의 |
| `R/` | 전처리·분석 R 코드와 실행 안내 |
| `results/week1/` | 1주차 전처리·시간 변수 검증 기록 |
| `results/week2/`, `results/week3/`, `results/lecture_update/` | 분석·진단·보조 결과와 단계별 해석 기록 |
| `docs/FINAL_INTERPRETATION_GUIDE.md` | 최종 정의·주/보조 분석·해석 문서 연결 |
| `data/processed/` | 코드 실행 시 생성되는 중간 자료 |

## 3주 역할 분담

| 담당 | 1주차 | 2주차 | 3주차 |
|---|---|---|---|
| 영아 | 원자료 품질·결측 확인 | 기술통계·KM·log-rank | Cox 진단·본인 슬라이드·PPT 통합 |
| 조은 | 시간·사건·림프절 변수 구성 | 다변량 Cox·가설검정 | 보정 결과·민감도 검토·본인 슬라이드 |
| 세은 | 보정변수 코딩·연구 근거·가설 | 지수·와이블 모형 | 모수모형 검증·코드 재실행·본인 슬라이드 |

- [1주차 이슈](https://github.com/jodkeun-dotcom/Biostatistics/issues/1)
- [2주차 이슈](https://github.com/jodkeun-dotcom/Biostatistics/issues/2)
- [3주차 이슈](https://github.com/jodkeun-dotcom/Biostatistics/issues/3)
- [조은 1주차 작업 PR #6](https://github.com/jodkeun-dotcom/Biostatistics/pull/6)

각자 작업 후 공동 검토하며 실제 완료한 항목만 이슈에서 체크합니다. 세 명 모두 분석·해석·슬라이드 작성·발표를 맡습니다.

## 제출 계획

확인한 과제 공지 기준으로 PPT 10~15장, 분석 코드와 데이터셋을 제출하고 10분 발표 및 5분 질의응답을 준비합니다. 교수님의 후속 안내가 있으면 이를 우선합니다.

## 기본 분석 대상과 처리안

양성 림프절 개수 집단은 0개 993명 / 1~3개 604명 / 4~9개 204명 / 10개 이상 103명입니다. N 병기로 재구성하지 않습니다.

[시간 0·음수·결측 및 순차 제외 처리안](results/week1/PROCESSING_NOTES.md), [기본 적격 집단별 결과](results/week1/node_groups_basic.csv)를 참고하세요. 검증은 `Rscript tests/test_week1_preprocessing.R`로 실행합니다.

## 공통 전처리 통합 완료

[영아·세은 확인 내용과 공통 표본 결정 기록](results/week1/COMMON_PREPROCESSING.md)을 참고하세요. 공통 표본 1,815명은 0개 937명 / 1~3개 583명 / 4~9개 195명 / 10개 이상 100명입니다. 원본 파일·행·기존 열을 보존하며 완전사례 분석의 선택 편향 가능성을 보고합니다. 검증은 `Rscript tests/test_common_preprocessing.R`로 실행합니다.

## 조은 2주차 Cox 분석

[코드](R/05_joeun_cox.R)와 [결과·가설검정·해석](results/week2/joeun/README.md)을 추가했습니다. 저장소 최상위에서 `Rscript R/05_joeun_cox.R`로 공통 전처리와 Cox 모형을 실행합니다. 같은 1,815명으로 M1·M2·M3와 Cohort 층화를 비교했으며, 비례위험 가정 위반 신호를 확인한 뒤 3주차 상세 진단·60개월 시간 효과 검토까지 완료했습니다. 잔여 위반이 있어 일정한 HR의 타당성이 입증된 것으로 해석하지 않습니다. 검증은 `Rscript tests/test_week2_cox.R`를 실행합니다.

## 2주차 교차 검토 기록

[교차 검토·완료 기준 체크리스트](docs/week2_cross_review_checklist.md)에 세 방향 검토, 관련 PR 병합, main 통합 실행 6단계 성공을 기록했습니다. 이 문서는 당시 2주차 교차 검토 이력입니다. 이후 공동 모형·보고 범위 결정과 3주차 상세 진단·20단계 통합은 완료됐으며, 현재 상태는 상단 안내를 따릅니다.


## 조은 3주차: 비례위험 확인·60개월 시간 효과

[코드](R/07_joeun_cox_time_effects.R)와 [진단·구간별 HR·한계](results/week3/joeun/README.md)를 추가했습니다. 저장소 최상위에서 `Rscript R/07_joeun_cox_time_effects.R`, `Rscript tests/test_week3_cox_time_effects.R`를 별도로 실행합니다. 기존 M2와 사전 지정 60개월 시간 효과를 비교하고, 보정변수의 시간 변화까지 허용한 탐색적 민감도를 구분했습니다. 구간별 진단에도 위반 신호가 남았습니다. 이후 영아의 독립 진단과 공동 결정으로 M2 유지·60개월 결과 동시 보고를 확정했으며, 이는 PH 가정 충족을 의미하지 않습니다.

## 영아 3주차: 기본 보정 Cox(M2) 진단

[코드](R/09_youngah_cox_diagnostics.R)와 [진단 요약·그림](results/week3/youngah/README.md)을 추가했습니다. 같은 1,815명으로 비례위험(`cox.zph`·scaled Schoenfeld), 나이·종양 크기의 함수 형태(Martingale 잔차), 영향력(dfbetas·한 명 제외 재적합)을 점검했습니다. 림프절 HR은 함수 형태·영향력 관측치에 견고했고, 비례위험 위반 신호는 남아 있습니다. 이후 팀은 M2 기준 모형 유지와 60개월 결과 동시 보고를 합의했습니다. 분석 완료와 가정 충족은 구분합니다. 실행은 `Rscript R/09_youngah_cox_diagnostics.R`, 검증은 `Rscript tests/test_week3_youngah_diagnostics.R`입니다.

## 수정 수업자료 반영 — 2026-11-16

[11월 16일 175쪽판 대조 이력·11월 17일 176쪽판 보완](docs/lecture_update_review.md)과 [보조 분석 결과](results/lecture_update/README.md)를 추가했습니다. 같은 공통 표본·보정변수로 지수·와이블·로그정규·로그로지스틱 AFT를 비교하고, 주변분포 Q-Q·logit/probit 진단을 보완했습니다. 결과 확인 후 추가한 탐색적 분석이며 기존 Cox 주 분석과 전처리를 유지합니다. 실행은 `Rscript R/11_lecture_parametric_extension.R`, 검증은 `Rscript tests/test_lecture_extension.R`입니다. `33df3e6` 기준 Windows·macOS 교차 재현을 완료했습니다([Windows](https://github.com/jodkeun-dotcom/Biostatistics/pull/20#issuecomment-6907147358), [macOS](https://github.com/jodkeun-dotcom/Biostatistics/pull/20#issuecomment-6908477383)). 이후 보조 결과 보고 범위 공동 합의와 PR #22/#23의 20단계 통합·병합 후 main 실행 E를 확인했습니다. 기존 실행일·커밋을 보존하며 이를 새로 전체 실행한 기록으로 바꾸지 않습니다.

## 3주차 최종 코드 통합

저장소 최상위에서 `Rscript R/run_all.R`로 전처리부터 PR #21의 보조 분석·테스트까지 **20단계**를 실행합니다. 필수 파일 누락이나 단계 실패 시 중단합니다. [실행 안내](docs/RUN_GUIDE.md)와 [최종 통합 검증 기록](docs/FINAL_INTEGRATION.md)을 참고하세요. 분석 수치·전처리·공동 채택한 모형과 보고 범위는 변경하지 않습니다.

## 보고서·PPT용 모형 설명 — 2026-11-17

[TR·HR·와이블 모수 설명과 선택 문구](docs/model_interpretation_for_report.md)에 보고서 문단·슬라이드용 요약·기존 결과 해석 예시를 정리했습니다. [176쪽 수업자료 대조](docs/lecture_update_review.md#8-11월-17일-재수정본과-모형-설명-보완)와 연결하며, 기존 분석·수치는 유지합니다. PR #24/#25 병합으로 세은의 수치·수식 교차 확인, 본문/노트 문구 선택 및 수정 조건 반영을 기록했습니다. 발표 배치·분량도 세 명이 동의했으며 실제 PPT 반영·제출물 공동 확인은 별도입니다.
