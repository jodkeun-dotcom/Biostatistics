# METABRIC 임상자료

## 팀 공통 원본

- 파일: [raw/brca_metabric_clinical_data.tsv](raw/brca_metabric_clinical_data.tsv)
- 자료: cBioPortal의 METABRIC 연구(`brca_metabric`)에서 내려받은 임상정보 TSV.
- 이 저장소에 올린 원본 확인 결과: **2,509행, 39개 열, 고유 Patient ID 2,509개**.
- 원본 파일을 그대로 보관한다. 결측 대체·분석 대상 제외·변수 변환을 하지 않았다.
- 원본 인원은 최종 분석 인원과 다르다. 생존정보·림프절 정보·보정변수의 결측과 유효성을 확인하여 분석 대상을 정한다.
- 저장소 등록일: 2026-11-10.

## 출처

- [METABRIC — cBioPortal 연구 페이지](https://www.cbioportal.org/study/summary?id=brca_metabric)
- [cBioPortal DataHub 공식 배포 저장소](https://github.com/cBioPortal/datahub/tree/master/public/brca_metabric)
- [Curtis 등(2012), METABRIC 원 연구 무료 원문](https://pmc.ncbi.nlm.nih.gov/articles/PMC3440846/)

현재 배포 파일의 2,509명을 2012년 원 논문의 분석 대상 수와 동일하게 쓰지 않는다. 사용 시 원 연구와 배포 출처를 인용하고 해당 출처의 이용 조건을 확인한다.

## 이번 생존분석의 변수

| 역할 | 원본 TSV 열 이름 | 정의 |
|---|---|---|
| 관측 시간 | `Overall Survival (Months)` | 최초 진단부터 사망 또는 마지막 추적까지의 개월 수 |
| 사건 | `Overall Survival Status` | `1:DECEASED`는 사망 사건 1, `0:LIVING`은 중도절단 0 |
| 핵심 설명변수 | `Lymph nodes examined positive` | 양성 림프절 개수 |
| 기본 보정 후보 | `Age at Diagnosis`, `Tumor Size`, `Neoplasm Histologic Grade` | 나이·종양 크기·조직학적 등급 |
| 수용체 | `ER Status`, `PR Status`, `HER2 Status` | 수용체 상태(범주형) |
| 추가 치료 변수 | `Chemotherapy`, `Hormone Therapy` | 기록된 항암·호르몬치료 여부 |

사건은 재발이나 유방암 특이 사망이 아닌 **모든 원인 사망**이다. 생존자의 관측 시간을 사망까지 걸린 시간으로 해석하지 않는다. 결측·미확인 사건 상태를 0으로 바꾸지 않는다.

림프절은 0개·1~3개·4~9개·10개 이상 집단으로 비교한다. 이 집단을 임상·병리 N0~N3 병기로 재구성하지 않는다.

## R에서 불러오기

저장소 최상위 폴더를 작업 폴더로 설정한 뒤 실행한다.

```r
metabric <- read.delim(
  "data/raw/brca_metabric_clinical_data.tsv",
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)
dim(metabric)
names(metabric)
table(metabric[["Overall Survival Status"]], useNA = "ifany")
```

R 패키지 내장자료를 사용하는 것이 아니다. `survival` 패키지는 이후 KM·Cox 등의 분석 함수 사용을 위해 활용한다.

## 파일 동일성

- 크기: 747,984 bytes
- SHA-256: `bfa894af00c08907c19f1ab549c89d625981a31b4dd737a313e0a32caff237ee`

이전에 제공한 METABRIC ZIP·병합 CSV와 같은 코호트이므로 서로 독립된 환자 자료처럼 행을 추가해서 합치지 않는다. 팀의 분석 원본은 이 TSV로 통일한다.
