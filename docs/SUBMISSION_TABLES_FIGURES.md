# 제출 파일 목록 — 표·그림 (영아)

- 정리일: 2026-11-17. [제출 자료 정리 이슈 #27](https://github.com/jodkeun-dotcom/Biostatistics/issues/27) 영아 담당.
- 대조 기준: main `1bb457db14ec3b59d34900eea6c793b8c454f760`. 아래 목록은 `git ls-files results/` 결과와 대조했다.
- **문서 작업만 했다.** 코드·데이터·결과는 바꾸지 않았고, 새 그림을 만들거나 분석을 다시 실행하지 않았다. 그림 16개는 직접 열어 보고, 결과 CSV는 짧은 경로에 꺼낸 사본에서 읽기만 했다(3절).
- 코드·데이터·실행 안내는 세은 담당 [제출 파일 목록](SUBMISSION_FILES_CODE_DATA.md)(PR #29, main `dd35dc9`에 병합), 변수 정의·해석은 조은 담당 [최종 해석 안내](FINAL_INTERPRETATION_GUIDE.md)(PR #28, main `951bf10`에 병합)다. 여기서는 다시 쓰지 않는다.
- **구분 기준:** 주 분석 = 분석계획서의 기본 분석(KM·log-rank, Cox M2 주 검정, 지수·와이블 기본 모형). 계획된 보조 = 사전 지정 민감도·진단(60개월 시간 효과 node_60, M3·Cohort 층화, 진단). 탐색적 = 사전 지정 탐색 후보인 림프절×ER 상호작용(후보 1개)과, 결과 확인 뒤 추가한 사후 탐색 보완(all_60, ER 시간 효과 비교, 네 분포 AFT, 집단별 σ, 꼬리 비교)을 구분해 적었다.
- **발표 배치**는 [이슈 #19 합의](https://github.com/jodkeun-dotcom/Biostatistics/issues/19)에서 정한 것만 적었다. 나머지 그림을 본문에 넣을지는 PPT 작업 때 정한다.

## 1. 그림 (PNG 16개)

공통: 집단 순서는 **0 / 1–3 / 4–9 / 10+**, 비교 기준은 **양성 림프절 0개**다. 시간축이 있는 그림은 **진단 후 개월** 기준이며, 로그·KM 변환 여부는 각 항목을 따른다(F12는 나이·크기, F13은 환자 순번이 가로축이다). 모두 공통 표본 1,815명(사망 1,041명)으로 그렸다.

| # | 파일 | 내용 | 구분 | 이슈 #19 배치 | 설명 문서 |
|---|---|---|---|---|---|
| F1 | `results/week2/youngah/figures/fig1_km_by_node_group.png` | 집단별 KM 곡선, `+` 중도절단, 0~300개월 위험집단 수 | 주 분석 | — | [영아 KM README](../results/week2/youngah/README.md) 2절 |
| F2 | `results/week2/youngah/figures/fig2_km_ci_by_group.png` | 집단별 KM과 95% CI(log 변환, Greenwood 분산), 패널별 위험집단 수 (PR #26) | 주 분석 | — | 같은 문서 2절 |
| F3 | `results/week2/figures/seeun_fig1_distribution_check.png` | 분포 점검(전체·집단별): 지수는 −log S(t) 대 t(개월), 와이블은 log(−log S(t)) 대 log(t) | 주 분석(모형 선택 점검) | — | [세은 2주차](../results/week2/SEEUN_PARAMETRIC.md) |
| F4 | `results/week2/figures/seeun_fig2_km_vs_parametric.png` | KM과 무보정 지수·와이블 곡선 비교 | 주 분석(적합 확인) | — | 같은 문서 |
| F5 | `results/week3/seeun/figures/seeun_w3_fig1_profile_survival.png` | 가상 조건(62세·23mm·등급2·ER+/PR+/HER2−)의 와이블·Cox M2 예측 생존곡선 | 주 분석(생존 추정) | — | [세은 3주차](../results/week3/seeun/SEEUN_WEEK3.md) |
| F6 | `results/week3/joeun/baseline_schoenfeld_nodes.png` | M2 림프절 더미 scaled Schoenfeld 잔차 | 계획된 보조(PH 진단) | — | [조은 3주차](../results/week3/joeun/README.md) |
| F7 | `results/week3/joeun/baseline_schoenfeld_covariates_1.png` | 같은 진단, 나이·크기·등급 | 계획된 보조 | — | 같은 문서 |
| F8 | `results/week3/joeun/baseline_schoenfeld_covariates_2.png` | 같은 진단, ER·PR·HER2 | 계획된 보조 | — | 같은 문서 |
| F9 | `results/week3/joeun/within_period_schoenfeld_nodes.png` | 60개월 전후 두 구간별 전체 보정모형(all_60과 계수·공분산·부분우도가 대응하는 구간별 적합)의 림프절 잔차 평활선 | 사후 탐색 보완(all_60의 구간 내 PH 진단). node_60 진단이 아님 | — | 같은 문서 |
| F10 | `results/week3/youngah/ph_nodes.png` | 림프절 더미별 β(t)와 1-df PH 검정 p (잔차 점 생략) | 계획된 보조(독립 PH 진단) | — | [영아 3주차](../results/week3/youngah/README.md) 1절 |
| F11 | `results/week3/youngah/ph_covariates.png` | 보정변수 β(t) | 계획된 보조 | — | 같은 문서 1절 |
| F12 | `results/week3/youngah/martingale.png` | 나이·크기 함수 형태(Martingale 잔차) | 계획된 보조 | — | 같은 문서 2절 |
| F13 | `results/week3/youngah/dfbetas.png` | 영향력(dfbetas), 큰 값 환자 ID 표시 | 계획된 보조 | — | 같은 문서 3절 |
| F14 | `results/lecture_update/marginal_logit_probit.png` | 로그로지스틱 logit·로그정규 probit 대 log(시간) 주변 변환도 | 사후 탐색 보완 | **예비 1** | [수업 보완 README](../results/lecture_update/README.md) |
| F15 | `results/lecture_update/youngah/weibull_hr_vs_cox.png` | 집단별 σ 와이블 HR(t)와 Cox 60개월 구간 HR | 사후 탐색 보완 | **예비 2** | [영아 보조 진단](../results/lecture_update/youngah/README.md) |
| F16 | `results/lecture_update/marginal_qq.png` | 네 분포 주변 Q-Q | 사후 탐색 보완 | 결과 폴더에만 보관 | [수업 보완 README](../results/lecture_update/README.md) |

## 2. 표 (결과 CSV)

본문이나 발표에서 수치를 가져올 표만 골랐다. 이 밖의 CSV는 각 폴더 README가 설명하는 재현·검증용 표로 그대로 제출한다(3-3).

| # | 파일 | 내용 | 구분 | 설명 문서 |
|---|---|---|---|---|
| T1 | `results/week2/youngah/table1_characteristics_by_node_group.csv` | 집단별 환자 특성(인원·사망·추적·나이·크기·등급·ER/PR/HER2·치료) | 주 분석 | [영아 KM README](../results/week2/youngah/README.md) 1절 |
| T2 | `results/week2/youngah/km_survival_60_120.csv` | 60·120개월 KM 생존확률·95% CI·위험집단 | 주 분석 | 같은 문서 2절 |
| T3 | `results/week2/youngah/km_median_survival.csv` | 중앙생존기간·95% CI | 주 분석 | 같은 문서 |
| T4 | `results/week2/youngah/km_number_at_risk.csv` | 0~300개월 위험집단 수 | 주 분석 | 같은 문서 |
| T5 | `results/week2/youngah/logrank_tests.csv`, `logrank_pairwise_holm.csv` | 전체 log-rank·보조 가중 검정, 사후 6쌍 Holm | 주 분석 | 같은 문서 |
| T6 | `results/week2/joeun/cox_hr.csv` | M1·M2·M3·S_cohort HR·95% CI | 주 분석(M2) + 계획된 보조(M1·M3·S_cohort) | [조은 2주차](../results/week2/joeun/README.md) |
| T7 | `results/week2/joeun/cox_node_joint_tests.csv` | 림프절 3df 조건부 LR(M2가 주 검정) | 주 분석 | 같은 문서 |
| T8 | `results/week2/joeun/cox_ph_screen.csv`, `results/week3/youngah/ph_tests_by_term.csv` | PH 검정(조은 선별, 영아 독립 진단) | 계획된 보조 | 조은 2주차, [영아 3주차](../results/week3/youngah/README.md) |
| T9 | `results/week3/joeun/node_hr_by_interval.csv`, `time_effect_LR_tests.csv` | 60개월 전후 림프절 HR, 시간 효과 LR | 계획된 보조(node_60) + 사후 탐색(all_60) | [조은 3주차](../results/week3/joeun/README.md) |
| T10 | `results/week3/youngah/form_sensitivity_node_hr.csv`, `loo_refit_top_nodes.csv` | 함수 형태 후보·한 명 제외 재적합의 림프절 HR 변화 | 계획된 보조 | 영아 3주차 2·3절 |
| T11 | `results/week3/joeun_model_comparison/node_HR_comparison.csv` | M2 대 M3(치료 추가) 림프절 HR 비교 | 계획된 보조 | [조은 모형 비교](../results/week3/joeun_model_comparison/README.md) |
| T12 | `results/week3/joeun_extra/er_interaction_LR.csv`, `er_time_sensitivity_LR.csv` | 림프절×ER 상호작용 3df 검정(`er_interaction_LR.csv`)과 ER 시간 효과 민감도(`er_time_sensitivity_LR.csv`) | 상호작용 = 사전 지정 탐색 후보(1개), ER 시간 효과 비교 = 사후 탐색 민감도 | [조은 추가 점검](../results/week3/joeun_extra/README.md) |
| T13 | `results/week2/seeun_parametric_coefficients.csv`, `seeun_model_fit_comparison.csv` | 지수·와이블 계수·TR·환산 HR, 적합 비교 | 주 분석 | [세은 2주차](../results/week2/SEEUN_PARAMETRIC.md) |
| T14 | `results/week3/seeun/seeun_w3_profile_predictions.csv` | 가상 조건의 와이블·Cox 생존확률·중앙값 | 주 분석(생존 추정) | [세은 3주차](../results/week3/seeun/SEEUN_WEEK3.md) |
| T15 | `results/lecture_update/model_comparison.csv`, `node_time_ratios.csv`, `profile_predictions.csv` | 네 분포 AIC·TR·가상 조건 생존확률 | 사후 탐색 보완 | [수업 보완 README](../results/lecture_update/README.md) |
| T16 | `results/lecture_update/scale_sensitivity.csv` | 공통 σ 대 집단별 σ LR | 사후 탐색 보완 | 같은 문서 |
| T17 | `results/lecture_update/youngah/tail_km_vs_models.csv`, `weibull_group_hr.csv` | 후기 KM 대 모형 생존확률, 와이블 HR(t) | 사후 탐색 보완 | [영아 보조 진단](../results/lecture_update/youngah/README.md) |

- `results/week1/`은 전처리·표본 선정 기록이다. 세은·조은 문서(1·2절)에서 다룬다.
- `results/final_integration/`은 통합 실행 검증 표다. 분석 결과 표가 아니다([FINAL_INTEGRATION.md](FINAL_INTEGRATION.md)).

## 3. 확인 결과

### 3-1. 파일 존재

- 1절 그림 16개와 2절 표 CSV 26개(파일 수 기준)가 main에 모두 있다.
- `results/` 아래 PNG는 이 16개가 전부다. 빠진 그림은 없다.

### 3-2. 그림: 제목·기준군·집단 순서·시간 단위

16개를 모두 열어 확인했다.

- **제목:** 각 그림 제목이 설명 문서의 내용과 맞다. F5 제목에는 가상 조건이 적혀 있다. F15 제목·부제에는 "group-specific sigma"와 가상 조건이 적혀 있다.
- **집단 순서·색:** 여러 집단을 함께 그린 그림(F1·F3·F4·F5·F14·F16)은 범례가 모두 0 / 1–3 / 4–9 / 10+ 순서다. 색도 같은 순서로 같다(초록·주황·보라·분홍). F15는 기준 0개와의 비라서 1–3 / 4–9 / 10+만 같은 색으로 그렸다. F2는 패널 순서가 같은 순서다.
- **기준군:** 림프절 계수 그림(F6·F9·F10·F13)의 패널 이름은 `node_group1-3`, `4-9`, `10+`다. 기준 0개는 패널로 그리지 않는다. F15 세로축은 "Hazard ratio vs 0 nodes"다.
- **시간 단위:** F1·F2·F4·F5·F10·F11·F15 가로축은 개월(Months/Time since diagnosis)이다. 다음은 캡션에 단위를 적어야 한다.
  - F6~F9는 `cox.zph` 기본 가로축 이름 "Time"이다. 설명 문서([조은 3주차](../results/week3/joeun/README.md))에 "개월, KM 시간변환 눈금"이라고 적혀 있다. **PPT에 쓸 때는 캡션에 "개월(KM 변환 눈금)"을 적는다.**
  - F3 (a)(c)의 가로축은 개월, (b)(d)는 "log(time)"이다. F14는 "log time (months)"다. F3 (b)(d)는 캡션에 "log(개월)"로 적는다. F3 (b)의 "LS slope = 1.32"는 **무보정** 주변분포의 기울기라서, 보정 와이블의 형상 k = 1.384(T13)와 함께 쓸 때는 캡션에 "무보정"을 적는다.
- **오류는 없었다.** 위 두 가지는 축 이름 표기 차이다. 그림을 다시 만들지 않고 캡션으로 보완한다.

### 3-3. 표: 집단 순서·기준군

- 짧은 경로 사본에서 `results/` 아래 CSV 86개(`week1/`·`final_integration/` 제외)를 읽기만 했다. 집단 열(`group`, `node_group`)이 있는 27개 열과 `node_group*` 항(term)의 순서를 확인했다.
- 모형별로 모두 0 → 1–3 → 4–9 → 10+ 순서였다.
- 예외는 `results/week3/youngah/dfbetas_top_nodes.csv` 하나다. 이 표는 영향력 크기 순위표라 집단 순서로 정렬하지 않은 것이 맞다.
- `reference` 열이 있는 표는 모두 기준이 `0`이었다.
- T1 인원(937 / 583 / 195 / 100, 합계 1,815명·사망 1,041명)은 [공통 전처리 기록](../results/week1/COMMON_PREPROCESSING.md)과 같다. 사후 쌍 비교(T5)의 n은 해당 두 집단의 합이다.

## 4. 재실행하지 않은 이유

이번 작업은 기존 파일의 목록과 표기 확인이다. 코드·데이터·결과를 바꾸지 않았으므로 분석을 다시 실행하지 않았다. 결과 재현 근거는 세은 [제출 파일 목록](SUBMISSION_FILES_CODE_DATA.md) 5절(20단계 통합, 병합 후 main 재실행 E)을 따른다. E 이후 바뀐 그림은 F2(PR #26) 하나다. PR #26은 Windows(영아)·macOS(조은)에서 `tests/test_week2_km.R` PASS와 결과 CSV 동일을 확인했다.

## 5. 확인 체크

- [x] 제출할 표·그림 목록과 경로 정리. 주 분석·계획된 보조·사전 지정 탐색·사후 탐색 보완을 구분했고 새 그림은 만들지 않았다.
- [x] 목록의 파일이 모두 있고 제목·기준군·집단 순서·시간 단위가 설명 문서와 일치. F3·F6~F9 가로축 단위는 PPT 캡션에 적는다.
- [ ] 세 담당 목록을 합친 공동 확인(이슈 #27 공동 항목).

## PR #30 리뷰 반영 기록

조은 리뷰(`ca99dcb` 기준)를 반영했다. 그림·결과는 바꾸지 않고 목록 설명만 고쳤다.

- **F9 분류 수정:** `R/07`의 `within_period_schoenfeld_nodes.png`는 `period_fits`(60개월 전후 두 구간의 전체 보정모형)에 `cox.zph`를 적용한 그림이다. `period_fits`는 all_60과 계수·공분산·부분우도가 대응하는지 코드에서 확인한다. 그래서 "계획된 보조(node_60 진단)"를 "사후 탐색 보완(all_60의 구간 내 PH 진단)"으로 고쳤다.
- **ER 범위 구분:** 림프절×ER 상호작용은 [분석계획서](analysis_plan.md) 10절의 사전 지정 탐색 후보(1개)다. ER 시간 효과 비교는 리뷰 뒤 추가한 사후 탐색 민감도다. 상단 구분 기준과 T12에 두 범위를 나눠 적었다. 이에 맞춰 "탐색적 보완"을 "사후 탐색 보완"으로 통일했다.
- **F3 설명:** 지수는 −log S(t) 대 t(개월), 와이블은 log(−log S(t)) 대 log(t)로 나눠 적었다.
- **시간축 범위:** "시간축은 모두 개월"을 "시간축이 있는 그림에 한함"으로 고쳤다. F12의 가로축은 나이·크기, F13의 가로축은 환자 순번이다.
- **링크:** `FINAL_INTERPRETATION_GUIDE.md`는 PR #28 병합(main `951bf10`)을 이 브랜치에 반영해 링크가 열리는 것을 확인했다. `SUBMISSION_FILES_CODE_DATA.md`도 PR #29 병합(main `dd35dc9`)을 반영해 링크가 열리는 것을 확인했다. 이 문서의 상대 링크는 모두 실제 파일로 열린다.
- **(세은 선택 의견) F3 기울기:** 3-2절에 F3 (b)의 "LS slope = 1.32"가 무보정 값이라 보정 와이블 k = 1.384와 구분해 캡션에 적는다고 덧붙였다.
