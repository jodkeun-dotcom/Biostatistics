# 팀 공통 전처리 통합 기록

## 출처와 통합 범위

- 세은 [PR #4](https://github.com/jodkeun-dotcom/Biostatistics/pull/4), 확인 커밋 `94e30c9b272fddb72613794085b6f2a88e43dbad`: 기본 보정변수·치료 변수·기준 수준·가용 인원.
- 영아 [PR #5](https://github.com/jodkeun-dotcom/Biostatistics/pull/5), 확인 커밋 `005d695c04dfee136556dd4babebb60f2a4585f9`: 원본 품질·Patient ID·결측 구조·가용 인원·수용체 일관성.
- 조은 PR #6: 시간·사건·림프절 집단·순차 제외 기준.
- 팀원 원본 스크립트와 보고서는 수정하거나 대신 병합하지 않았다. 검증한 코딩을 `R/04_prepare_common.R`에 통합했다.

## 재현 및 비교

영아·세은의 스크립트를 실제 원본으로 각각 실행해 원본 행·ID 순서와 가용 인원을 비교했다. 세은의 cov_df와 공통 자료에서 age, size_mm, grade, er, pr, her2, chemo, hormone, menopause, cohort 10개 벡터가 값·자료형·기준 수준까지 정확히 같았다.

| 단계 | 인원 | 사망 | 중도절단 |
|---|---:|---:|---:|
| 원본 전체 | 2,509 | 1,144 | 837 |
| 시간·사건 정보 있음 | 1,981 | 1,144 | 837 |
| 양수 시간·사건 | 1,980 | 1,144 | 836 |
| + 림프절 유효(기본 적격) | 1,904 | 1,104 | 800 |
| + 기본 보정변수 완전 | 1,815 | 1,041 | 774 |
| + 항암·호르몬치료 완전(공통 표본) | 1,815 | 1,041 | 774 |

원본에는 사건 상태가 결측인 528명이 있어 원본 n은 사망+중도절단 합계와 다르다. 기본 적격 1,904명 중 보정변수 결측으로 89명이 추가 제외된다. 변수별 결측은 겹치므로 합산하지 않는다. 0개월 1명은 원래 종양 크기·등급도 결측이어서 시간 양수 기준을 추가해도 공통 표본은 1,815명으로 유지된다.

## 공통 변수 사전

| 변수 | 처리 | 기준 수준 / 역할 |
|---|---|---|
| patient_id | 원본 Patient ID와 같은 순서·고유성 검증 | 환자 식별자 |
| time_months / event | 개월, 사망 1·중도절단 0·미확인 NA | 결과변수 |
| nodes_positive / node_group | 개수, 0 / 1-3 / 4-9 / 10+ | 0개, N 병기 아님 |
| age / size_mm | 숫자형, 나이(년)·종양 크기(mm, 세은 사전 기준) | 기본 보정 |
| grade | 순서형이 아닌 3범주 factor | 1 |
| er / pr / her2 | 각각 2범주 factor | Negative |
| chemo / hormone | 각각 2범주 factor | NO, 치료 추가 모형 |
| menopause | Pre/Post factor로 보존 | 나이 50세 분류와 일치, 기본 모형 제외 |
| cohort | 1~9 범주 factor로 보존 | 기본 연속형 공변량으로 넣지 않음, 층화 민감도 후보 |

ER은 `ER Status`, HER2는 `HER2 Status`를 사용한다. IHC의 `Positve` 표기는 비교용 복사본에서만 교정하며 원본 열은 바꾸지 않는다. NPI·Tumor Stage는 림프절 정보를 포함하므로 기본 보정모형에 중복 투입하지 않는다. 큰 종양·높은 림프절 수는 오류 근거 없이 삭제하지 않는다.

## 모형 간 같은 표본 사용

`analysis_common` 1,815명을 기본 KM·log-rank와 Cox 모형 1(림프절), 모형 2(나이·크기·등급·ER/PR/HER2), 모형 3(치료 추가), 지수·와이블 비교에 사용한다. 1,904명 자료를 활용한 보조 KM을 제시하면 보조 분석으로 표시해 구분한다. 추가 변수를 선택하거나 결측 처리법을 바꾸면 비교 모형의 공통 표본을 다시 확정한다.

공통 전처리에서 치료 추가 전후 HR을 총효과·직접효과·매개효과로 해석하지 않는다. PR #4의 이 문구는 재리뷰로 수정 요청했다. 치료는 무작위 배정이 아니므로 추가 정보 보정에 따른 관련성 비교로 보고한다.

## 결측 구조와 원본 보존

생존시간과 사건 상태가 함께 결측인 528명의 구성은 다음과 같다. 아래 Cohort별 구분은 서로 겹치지 않는다. 근거는 [Cohort별 생존정보 가용표](common_cohort_availability.csv)와 원자료의 Patient ID 대조다.

| 구분 | 생존정보 없음 | 설명 |
|---|---:|---|
| Cohort 1 | 287 | 전체 809명 중 35.5% |
| Cohort 6~9 | 230 | 각 Cohort 전원: 3·105·82·40명 |
| Cohort 결측 | 11 | Cohort를 확인할 수 없음 |
| 합계 | 528 | 시간·사건 결측이 겹치므로 한 번만 제외 |

같은 528명을 ID 접두어로 구분하면 `MTS-T` 환자 524명 전원과 `MB-` 환자 4명(MB-0025, MB-0326, MB-0329, MB-0547)이다. ID별 구분은 위 Cohort별 구분과 같은 환자들을 다른 기준으로 요약한 것이므로 두 표의 수를 더하지 않는다.

따라서 생존정보가 있는 1,981명과 최종 공통 분석 표본 1,815명은 모두 **MB 환자·Cohort 1~5**에 한정된다. 이는 해당 범위의 모든 환자를 포함한다는 뜻은 아니다. Cohort 1에서도 3분의 1 이상이 생존정보 결측으로 제외되고, 이후 림프절·보정변수 결측으로 추가 제외가 발생한다. 결측이 무작위라는 근거가 없으므로 완전사례 분석에 선택 편향이 있을 수 있으며, 결과를 생존정보가 없는 MTS-T 환자·Cohort 6~9, 원자료 전체 또는 모든 유방암 환자에게 그대로 일반화할 수 없다.

생존정보가 없는 환자를 중도절단이나 임의 사망시간으로 채우지 않는다. 폐경 상태가 나이 50세 구분과 일치하고 ER와 IHC 불일치가 128건임을 별도로 재현했다.

원본 SHA-256은 `bfa894af00c08907c19f1ab549c89d625981a31b4dd737a313e0a32caff237ee`로 유지됐다. 전체 표시 자료에서도 기존 39개 열·전체 2,509행·ID 순서가 동일함을 검증했다. 결과는 `results/week1/`로 모으고, 생성 RDS는 `.gitignore`의 `data/processed/`에 저장한다.

## 실행과 검증

```r
source("R/04_prepare_common.R")
str(analysis_common)
table(analysis_common$node_group, analysis_common$event)
```

터미널 검증: `Rscript tests/test_week1_preprocessing.R`, `Rscript tests/test_common_preprocessing.R`.

생성 RDS: `data/processed/metabric_common_all.rds`(전체 표시), `data/processed/analysis_common.rds`(공통 표본). 요약표: common_availability, common_groups, common_covariate_missing, common_coding_checks, common_cohort_availability, team_reconciliation CSV.

코드 통합과 데이터 확인까지 완료한 단계이며 실제 생존분석·가설검정·팀원의 교차 승인까지 완료했다고 뜻하지 않는다.
