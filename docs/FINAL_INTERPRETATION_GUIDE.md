# 최종 해석·변수 정의 안내

- 정리일: 2026-11-17. [제출 자료 정리 이슈 #27](https://github.com/jodkeun-dotcom/Biostatistics/issues/27) 조은 담당.
- 대조 기준: main `1bb457db14ec3b59d34900eea6c793b8c454f760`. 새 분석 없이 기존 정의·해석·근거 문서를 연결한다.
- **분석·진단·민감도·코드 통합·기존 재현 검증은 완료했다.** 문구·배치 합의와 실제 PPT 제작·발표·최종 제출 확인은 서로 다르다. 이 안내는 PPT나 발표자 노트를 새로 작성한 기록이 아니다.

## 1. 데이터·결과변수·분석 대상

| 항목 | 최종 정의 | 기존 근거 |
|---|---|---|
| 자료 | cBioPortal METABRIC 외부 공개 임상자료, 원본 2,509명·39열. R 패키지 내장자료가 아님 | [출처·원 연구·원본 확인](../data/README.md) |
| 시작·시간 | 유방암 진단부터 사망 또는 마지막 추적까지의 개월 수. 원본 Overall Survival (Months) → time_months | [공통 변수 사전·전처리](../results/week1/COMMON_PREPROCESSING.md) |
| 사건·중도절단 | 모든 원인 사망 1, 마지막 추적 시 생존 0(우측 중도절단). 미확인·결측은 NA로 유지하며 0으로 바꾸지 않음 | [사건 코딩 코드](../R/02_prepare_os_event.R) |
| 분석 적격 | 시간>0, 사건 확인, 양성 림프절 정보 유효. 0개월·결측은 원본에 보존하고 분석에서 제외 | [제외 처리안](../results/week1/PROCESSING_NOTES.md) |
| 기본 적격 보조 표본 | 1,904명: 사망 1,104명·중도절단 800명. 주 표본과 구분하는 보조 KM에 사용 | [공통 전처리 선정표](../results/week1/COMMON_PREPROCESSING.md) |
| 공통 주 표본 | **1,815명: 사망 1,041명·중도절단 774명**. 나이·크기·등급·ER/PR/HER2 및 치료 정보가 완전한 동일 표본 | [공통 전처리 코드](../R/04_prepare_common.R) |
| 핵심 설명변수 | Lymph nodes examined positive → nodes_positive, node_group. **0 / 1–3 / 4–9 / 10+개**, 기준 0개, 순서형이 아닌 factor. N0~N3 병기를 재구성하지 않음 | [집단·적격 생성](../R/03_prepare_nodes_and_eligibility.R) |
| 주 표본 집단별 인원 | 같은 순서로 **937 / 583 / 195 / 100명** | [공통 전처리 기록](../results/week1/COMMON_PREPROCESSING.md) |
| 기본 보정변수 | 나이 age(1세), 종양 크기 size_mm(1mm), 등급 grade(범주·기준 1), ER/PR/HER2(각 기준 Negative) | [공통 변수 사전](../results/week1/COMMON_PREPROCESSING.md) |
| 추가 변수 | chemo/hormone(기준 NO)는 M3, cohort는 층화 민감도. 폐경 추정·NPI·전체 병기는 M2에 중복 투입하지 않음 | [분석계획서](analysis_plan.md), [Cox 모형 구성](../results/week2/joeun/README.md) |

원본→생존정보 있음 1,981명→양수 시간 1,980명→기본 적격 1,904명→공통 완전사례 1,815명이다. 원본의 생존정보 결측 528명을 중도절단으로 포함하지 않는다. 공통 표본은 MB 환자·Cohort 1~5에 한정되며 원자료 전체나 모든 유방암 환자를 대표한다고 단정하지 않는다.

## 2. 주 분석과 보조 분석을 찾는 순서

| 구분 | 읽을 내용 | 근거 문서 |
|---|---|---|
| 보정 전 생존 비교 | KM, 60·120개월 생존확률·95% CI(log 변환, Greenwood 분산)·중앙값·위험집단 수, 전체 log-rank 및 계획된 보조 가중 검정, 사후 6쌍 Holm | [영아 KM·log-rank](../results/week2/youngah/README.md) |
| **기준 모형·주 검정** | **Cox M2**: node_group+age+size_mm+grade+er+pr+her2. 관심 검정은 다른 보정항을 유지하고 림프절 계수 3개=0인지 보는 조건부 LR(df=3) | [M2·주 검정·HR](../results/week2/joeun/README.md) |
| 핵심 시간 효과 보완 | 계획된 node_60: (0,60]·(60,T] 림프절 HR. all_60 및 ER 시간 효과 비교는 추가 탐색적 민감도 | [60개월 결과·잔여 PH 위반](../results/week3/joeun/README.md) |
| 치료·Cohort 민감도 | M3=M2+chemo+hormone, S_cohort=M2+strata(cohort). 동일 공통 표본 비교. M1은 림프절만 넣은 무보정 비교 | [M1/M2/M3·Cohort](../results/week2/joeun/README.md), [치료 추가 비교](../results/week3/joeun_model_comparison/README.md) |
| 독립 진단 | PH·scaled Schoenfeld, 나이/크기 함수 형태, 영향력 검토. 주 모형을 유의한 결과에 맞춰 교체하지 않음 | [영아 독립 진단](../results/week3/youngah/README.md) |
| 공선성·ER 탐색 | 림프절×ER 한 후보의 공동 검정과 시간 효과 민감도. 확증적 효과 차이 주장에 사용하지 않음 | [조은 추가 점검](../results/week3/joeun_extra/README.md) |
| 기본 모수모형 | 지수·와이블 비교, 가상 프로필의 생존확률·중앙생존 추정 | [2주차 원본 결과](../results/week2/SEEUN_PARAMETRIC.md), [지수·와이블 비교표](../results/week2/seeun_model_fit_comparison.csv), [3주차 생존 추정·검증](../results/week3/seeun/SEEUN_WEEK3.md) |
| 사후 AFT 보완 | 동일 표본·M2 변수의 네 분포 비교·TR·주변 Q-Q/logit/probit, 집단별 σ 민감도 | [AFT 결과·한계](../results/lecture_update/README.md) |
| 꼬리·시간별 HR 보완 | 후기 위험집단·추정 불확실성, 집단별 σ 와이블 HR(t)와 Cox 구간 HR 구분 | [영아 보조 진단](../results/lecture_update/youngah/README.md) |

주 검정의 유의수준은 0.05다. 전체 log-rank 유의 시 사후 6쌍 Holm 보정을 사용한다. 다른 민감도·탐색 검정은 연구 전체의 다중검정 오류율을 통제한 결과라고 하지 않는다. 모수모형의 전체우도 AIC와 Cox 부분우도 AIC를 단순 합쳐 순위화하지 않는다.

## 3. 최종 해석을 읽는 곳

상세 문단·수식·기존 수치 설명을 다시 작성하지 않고 [HR·TR·와이블 모수 설명](model_interpretation_for_report.md)을 사용한다. 특히 6절은 PR #25에서 선택·수정한 본문/노트 문구다.

- **HR과 TR 구분:** HR은 순간 위험률의 비, 공통 σ AFT TR은 대응 생존시간 분위수의 비다. 사망확률 비·개인의 남은 수명 배수로 바꾸지 않는다.
- **잔여 PH 위반:** M2는 기준 요약으로 유지하고 60개월 전후 결과를 함께 보고한다. 진단 완료는 가정 충족·위반 해결 완료와 다르다.
- **모수 가정:** 공통 σ 네 분포 중 와이블 AIC가 가장 작았다는 사실과 공통 σ 가정 위반 신호를 함께 해석한다. 집단별 σ는 대안이며, 위반된 가정으로 부르지 않는다.
- **관찰자료·결측·일반화:** 관련성은 치료 인과효과가 아니다. 완전사례 선택 편향, MB/Cohort 1~5 한정, 과거 해외 코호트와 현재 치료 환경의 차이를 명시한다.
- **가상 프로필:** 62세·23mm·등급2·ER+/PR+/HER2−의 조건부 추정은 전체 평균이나 특정 환자의 사망일 예측이 아니다. 후기 작은 위험집단·분포별 점추정 범위와 CI를 구분한다.

실제 모형·보고 범위 공동 결정 근거는 [이슈 #3의 11월 16일 기록](https://github.com/jodkeun-dotcom/Biostatistics/issues/3), 수업 보완·문구 확인은 [이슈 #19](https://github.com/jodkeun-dotcom/Biostatistics/issues/19)에 있다.

## 4. 현재 안내와 과거 기록을 구분하는 방법

- **현재 읽기 시작점:** 이 안내와 [루트 README](../README.md).
- **과거 계획·주차별 결과:** 분석계획서와 실행일이 적힌 결과 README는 당시 범위·재현 조건의 기록이다. “당시 미실시/공동 결정 대기”를 현재 전체 프로젝트 상태로 해석하지 않는다. 과거 계획을 결과에 맞춰 소급 수정하지 않았다.
- **완료 근거:** PR #24/#25는 병합됐고 정의·해석·문구 선택을 반영했다. 20단계 통합과 병합 후 실제 main 재실행 E는 [통합 검증](FINAL_INTEGRATION.md), [세은 E 기록](../results/week3/seeun/SEEUN_WEEK3.md)을 함께 읽는다. 이번 정리를 최신 main의 새 전체 실행이라고 하지 않는다.
- **미완료 구분:** PPT 실제 반영·리허설·제출물 공동 검토는 별도다. 제출 자료 정리 담당별 상태는 [이슈 #27](https://github.com/jodkeun-dotcom/Biostatistics/issues/27)을 따른다. 코드·파일을 성공적으로 실행했다고 이 항목까지 완료로 바꾸지 않는다.
- [실행 방법·패키지·경로](RUN_GUIDE.md)와 [원본·자료 출처](../data/README.md)를 사용한다. 이번 문서 정리는 분석·원자료·수치 변경이 없어 전체 분석을 다시 실행하지 않는다.
