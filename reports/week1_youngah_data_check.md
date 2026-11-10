# [1주차] 영아 — METABRIC 원자료 품질 확인 결과

- 담당: 영아 / 교차 검토: 세은(결측 집계 확인)
- 코드: `R/01_youngah_data_quality.R` (base R만 사용, 원본 수정 없음)
- 출력 표: `output/week1_youngah/*.csv`
- 이 문서는 현황 기록이다. 제외 기준과 최종 분석 인원은 세 명이 회의에서 확정한다.

## 1. 출처 기록

| 항목 | 내용 |
|---|---|
| 자료 | cBioPortal METABRIC 연구(`brca_metabric`) 임상정보 TSV |
| 연구 페이지 | https://www.cbioportal.org/study/summary?id=brca_metabric |
| 공식 배포 저장소 | https://github.com/cBioPortal/datahub/tree/master/public/brca_metabric |
| 원 연구 | Curtis C, et al. (2012). *Nature* 486:346–352. https://pmc.ncbi.nlm.nih.gov/articles/PMC3440846/ |
| 팀 원본 파일 | `data/raw/brca_metabric_clinical_data.tsv` |
| 다운로드일 | ____(내려받은 사람이 기입) / 저장소 등록일 2026-11-10 |
| 크기 | 747,984 bytes |
| SHA-256 | `bfa894af00c08907c19f1ab549c89d625981a31b4dd737a313e0a32caff237ee` (README 값과 일치) |
| 구조 | 2,509행 × 39열, 1행 = 환자 1명 |
| Patient ID | 고유 2,509개, **중복 0건**. Sample ID도 2,509개 고유, `Number of Samples Per Patient`는 모두 1 |
| 기타 | `Study ID`는 모두 `brca_metabric`, `Sex`는 모두 Female, `Sample Type`은 모두 Primary |

2012년 원 논문의 분석 인원과 현재 배포 파일의 2,509명은 같지 않으므로 같은 숫자로 인용하지 않는다.

## 2. 주요 변수 결측·범위 확인표 (원본 2,509명 기준)

| 역할 | 변수 | 결측(%) | 범위 / 수준별 빈도 |
|---|---|---|---|
| 생존 결과 | Overall Survival (Months) | 528 (21.0%) | 0 ~ 355.2, 중앙 116.5 (Q1 60.9, Q3 185.1) |
| 생존 결과 | Overall Survival Status | 528 (21.0%) | 1:DECEASED 1,144 / 0:LIVING 837 |
| 생존 결과 | Patient's Vital Status | 529 (21.1%) | Living 837 / Died of Disease 646 / Died of Other Causes 497 |
| 핵심 설명 | Lymph nodes examined positive | 266 (10.6%) | 0 ~ 45, 중앙 0 (Q3 2), 모두 정수 |
| 기본 보정 | Age at Diagnosis | 11 (0.4%) | 21.9 ~ 96.3세, 중앙 61.1 |
| 기본 보정 | Tumor Size | 149 (5.9%) | 1 ~ 182, 중앙 22.4 (Q1 17, Q3 30) |
| 기본 보정 | Neoplasm Histologic Grade | 121 (4.8%) | 1: 214 / 2: 976 / 3: 1,198 |
| 기본 보정 | ER Status | 40 (1.6%) | Positive 1,825 / Negative 644 |
| 기본 보정 | PR Status | 529 (21.1%) | Positive 1,040 / Negative 940 |
| 기본 보정 | HER2 Status | 529 (21.1%) | Negative 1,733 / Positive 247 |
| 추가 검토 | Chemotherapy | 529 (21.1%) | NO 1,568 / YES 412 |
| 추가 검토 | Hormone Therapy | 529 (21.1%) | YES 1,216 / NO 764 |
| 추가 검토 | Inferred Menopausal State | 529 (21.1%) | Post 1,556 / Pre 424 |
| 추가 검토 | Cohort | 11 (0.4%) | 1 ~ 9 (숫자로 저장되어 있으나 범주형) |
| 중복 주의 | Nottingham prognostic index | 222 (8.8%) | 1.0 ~ 7.2 |
| 중복 주의 | Tumor Stage | 721 (28.7%) | 0: 24 / 1: 630 / 2: 979 / 3: 144 / 4: 11 |

전체 39개 열의 결측 현황은 `output/week1_youngah/table_all39_missing.csv`에 있다.

## 3. 단계별 가용 인원

| 단계 | 인원 | 사망 | 원본 대비 |
|---|---:|---:|---:|
| ① 원본 전체 | 2,509 | 1,144 | 100.0% |
| ② 생존 시간·상태 모두 있음 | 1,981 | 1,144 | 79.0% |
| ②′ ② 중 관측 시간 > 0 | 1,980 | 1,144 | 78.9% |
| ③ ② + 양성 림프절 수 있음 | 1,905 | 1,104 | 75.9% |
| ④ ③ + 기본 보정변수 6개(나이·크기·등급·ER·PR·HER2) 모두 있음 | 1,815 | 1,041 | 72.3% |
| ⑤ ④ + 치료·폐경·Cohort 모두 있음 | 1,815 | 1,041 | 72.3% |

생존정보가 있는 1,981명 안에서 변수별 결측은 림프절 76, 등급 88, 종양 크기 26, PR·HER2·치료·폐경 각 1, 나이·ER·Cohort 0이다. 인원을 줄이는 것은 주로 **림프절과 등급, 종양 크기**다.

⑤가 ④와 같으므로, 치료·폐경·Cohort를 추가 모형에 넣어도 ④ 표본에서는 인원이 더 줄지 않는다. 모형 비교를 같은 표본으로 하기에 유리하다.

## 4. 결측 구조 메모

- **생존정보 결측 528명 중 524명은 Patient ID가 `MTS-T`로 시작한다.** `MTS-T` 524명은 모두 생존정보가 없고, `MB-` 1,985명 중 생존정보가 없는 사람은 4명뿐이다.
- 생존정보 결측은 Cohort 6~9(230명), Cohort 결측(11명) 전원과 Cohort 1의 287명이다. Cohort 2~5에는 생존정보 결측이 없다.
- PR·HER2·치료·폐경 상태(529명 결측)도 거의 같은 사람에게서 비어 있다. 무작위 결측이라기보다 **임상 추적정보가 없는 하위 집단이 따로 들어 있는 구조**로 보인다.
- 따라서 생존정보가 없는 사람은 결측 대체 대상이 아니라 **생존분석 범위 밖**으로 기록하는 것이 맞다. 최종 보고서에는 이 528명을 제외 사유와 함께 적는다.

## 5. 이상값·일관성 점검

| 점검 | 해당 | 메모 |
|---|---:|---|
| OS 시간 = 0 | 1 | MB-0284 (LIVING). 시간 0 처리안은 조은이 결정 |
| OS 시간 < 0 | 0 | |
| OS 시간 < 1개월 | 3 | MB-0284(0, LIVING), MB-0627(0.77, LIVING), MB-6229(0.10, DECEASED) |
| OS 시간 > 300개월 | 13 | 25년 이상 추적. 오류 근거는 없음 |
| 시간·상태 중 하나만 결측 | 0 | 둘은 항상 함께 있거나 함께 없다 |
| OS DECEASED인데 Vital Status 결측 | 1 | MB-5130. 사건 코딩에는 영향 없음 |
| OS 상태와 Vital Status 불일치 | 0 | LIVING 837명 = Living 837명, DECEASED는 사망 원인 두 범주로 나뉨 |
| 양성 림프절 수 ≥ 10 | 119 | 10개 이상 집단 크기 |
| 양성 림프절 수 ≥ 30 | 5 | 최대 45. 검사 림프절이 많은 경우로 가능한 값, 삭제하지 않음 |
| Tumor Size > 100 | 8 | 최대 182. 단위는 mm로 보이나 세은이 단위 확인 |
| 진단 나이 < 30세 | 17 | 최소 21.9세, 가능한 범위 |
| ER IHC 열 `Positve` 철자 | 1,817 | 원본 표기 오류. 분석에는 `ER Status` 사용 |
| `ER Status`와 ER IHC 불일치 | 128 | 두 측정 방법 차이. `ER Status`로 통일하자고 제안 |

개별 확인 대상 환자 목록은 `output/week1_youngah/table5_flagged_patients.csv`에 있다.

참고로 양성 림프절 수를 0 / 1–3 / 4–9 / 10+ 로 나누면 1,196 / 695 / 233 / 119명, 결측 266명이다(원본 2,509명 기준, 집단 변수 생성은 조은 담당).

## 6. 회의 때 함께 정할 것

1. 생존정보 결측 528명(대부분 `MTS-T`)은 분석 범위 밖으로 두고, 제외 흐름도의 첫 단계로 기록한다.
2. OS 시간 0인 1명(MB-0284)을 제외할지, 작은 값(예: 0.5일)으로 바꿀지 정한다. 이 환자는 종양 크기가 결측이라 ④ 표본에는 원래 들어가지 않는다.
3. 기본 분석 표본은 ④ 1,815명(사망 1,041명)을 후보로 한다. KM·log-rank도 같은 표본으로 할지, ③ 1,905명으로 할지 정한다.
4. 수용체 상태는 `ER Status`·`PR Status`·`HER2 Status` 열을 사용한다(IHC·SNP6 열은 쓰지 않음).
5. `Cohort`는 숫자로 읽히므로 모형에 넣을 경우 반드시 factor로 바꾼다. 다만 ④ 표본에는 Cohort 1~5만 남는다.
6. `Tumor Stage`(28.7% 결측)와 NPI는 림프절 정보를 포함하므로 기본 모형에 넣지 않는다.

## 7. 실행 방법

```r
# 저장소 최상위 폴더에서
source("R/01_youngah_data_quality.R", encoding = "UTF-8")
```

실행하면 위 표의 수치가 콘솔에 나오고 `output/week1_youngah/`에 CSV 7개가 저장된다.
