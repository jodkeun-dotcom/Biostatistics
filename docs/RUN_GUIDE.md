# 실행 안내 (원본 → 전처리 → 분석 → 표·그림)

3주차 재실행 확인 담당: 세은. 제출용 코드와 데이터셋을 처음부터 다시 실행하는 방법이다.

## 1. 준비

| 항목 | 내용 |
|---|---|
| R | 4.x. 확인한 버전: macOS R 4.6.1, Windows R 4.5.3 |
| 패키지 | **`survival` 하나만 필요하다** (`install.packages("survival")`). 확인한 버전: 3.8-12(macOS), 3.8-6(Windows). 나머지는 base R(`stats`, `graphics`, `tools`)이다 |
| 원본 데이터 | `data/raw/brca_metabric_clinical_data.tsv` (저장소에 포함, 2,509행·39열) |
| 출처 | cBioPortal METABRIC(`brca_metabric`) 임상 TSV. 출처·원 연구·이용 조건은 [`data/README.md`](../data/README.md) |
| 로케일 | 한글 주석이 있어서 UTF-8 로케일에서 실행한다(Linux·macOS 기본값). Windows에서 R 4.1 이하는 `source(..., encoding = "UTF-8")` |
| 폴더 위치 (Windows) | **`C:\work\Biostatistics`처럼 짧은 경로에 clone한다.** 저장소를 깊은 폴더에 두면 결과 파일의 전체 경로가 Windows 경로 길이 제한(260자)을 넘어 저장이 실패할 수 있다(영아 님 실제 확인) |

## 2. 전체 실행 (권장)

**저장소 최상위 폴더**에서 실행한다. 모든 경로가 이 폴더 기준의 상대 경로다.

```sh
Rscript R/run_all.R
```

Windows에서 `Rscript`가 PATH에 없으면 전체 경로로 실행한다.

```bat
"C:\Program Files\R\R-4.x.x\bin\Rscript.exe" R/run_all.R
```

`R/run_all.R`은 아래 단계를 새 R 프로세스로 하나씩 실행한다. 단계마다 공통 전처리부터 다시 만들기 때문에, 이전 세션의 객체에 의존하지 않는다. 필수 분석·테스트 파일 20개 중 하나라도 없으면 실행 전에 중단한다. 실행 중 실패하면 그 단계에서 멈추고 로그 위치를 알려 준다(`results/run_logs/`, Git 제외).

| 순서 | 담당 | 내용 | 파일 | 주요 결과 |
|---|---|---|---|---|
| 1 | 조은 | 공통 전처리 01~04 | `R/04_prepare_common.R` | `results/week1/common_*.csv`, `data/processed/analysis_common.rds` |
| 2·3 | 공동 | 1주차·공통 전처리 테스트 | `tests/test_week1_preprocessing.R`, `tests/test_common_preprocessing.R` | PASS 출력 |
| 4 | 영아 | 기술통계·KM·log-rank | `R/06_youngah_km_logrank.R` | `results/week2/youngah/` |
| 5 | 세은 | 지수·와이블 모수모형 | `R/05_seeun_parametric_models.R` | `results/week2/seeun_*.csv`, `results/week2/figures/` |
| 6 | 조은 | 다변량 Cox·가설검정 | `R/05_joeun_cox.R` | `results/week2/joeun/` |
| 7·8 | 공동 | 2주차 KM·Cox 테스트 | `tests/test_week2_km.R`, `tests/test_week2_cox.R` | PASS 출력 |
| 9 | 조은 | PH 진단·60개월 시간 효과 | `R/07_joeun_cox_time_effects.R` | `results/week3/joeun/` |
| 10 | 공동 | 3주차 시간 효과 테스트 | `tests/test_week3_cox_time_effects.R` | PASS 출력 |
| 11 | 조은 | 동일 표본 M2·M3 비교 | `R/08_joeun_compare_M2_M3.R` | `results/week3/joeun_model_comparison/` |
| 12 | 영아 | Cox M2 진단(PH·함수 형태·영향력) | `R/09_youngah_cox_diagnostics.R` | `results/week3/youngah/` |
| 13 | 공동 | 3주차 진단 테스트 | `tests/test_week3_youngah_diagnostics.R` | PASS 출력 |
| 14 | 조은 | 공선성·중복 정보·림프절×ER 상호작용 | `R/10_joeun_remaining_checks.R` | `results/week3/joeun_extra/` |
| 15 | 공동 | 3주차 조은 추가 분석 테스트 | `tests/test_week3_joeun_remaining.R` | PASS 출력 |
| 16 | 세은 | 모수모형 검증·환자 조건 생존 추정 | `R/08_seeun_week3_parametric_checks.R` | `results/week3/seeun/` |
| 17 | 조은 | 네 분포 AFT 비교·분포 진단(수업자료 보완, 탐색적) | `R/11_lecture_parametric_extension.R` | `results/lecture_update/` |
| 18 | 공동 | 수업자료 보완 테스트 | `tests/test_lecture_extension.R` | PASS 출력 |
| 19 | 영아 | 후반 불확실성·와이블 HR(t)와 Cox 비교（탐색적） | `R/12_youngah_tail_check.R` | `results/lecture_update/youngah/` |
| 20 | 공동 | 후반 불확실성·HR(t) 테스트 | `tests/test_youngah_tail_check.R` | PASS 출력 |

- 실행 순서는 수업 흐름(KM → log-rank → 지수·와이블 → Cox → 진단)을 따른다. 파일 번호는 작성 순서라 실행 순서와 다를 수 있다.
- 최종 통합 실행은 위 **20단계 전부 성공**해야 한다. 파일 누락을 건너뛰어 성공으로 처리하지 않는다. 새 분석을 추가하면 실행 목록과 이 단계표를 함께 갱신한다.
- 19단계는 9단계가 생성한 `results/week3/joeun/node_hr_by_interval.csv`를 읽으므로 9단계 이후에 둔다. 17·19단계의 보조 분석은 기본 모형을 교체하지 않는다.
- 한 단계만 다시 볼 때는 해당 파일을 직접 실행해도 된다(예: `Rscript R/08_seeun_week3_parametric_checks.R`). 각 파일이 공통 전처리부터 자동으로 실행한다.

## 3. 실행 후 확인

1. 마지막에 출력되는 **실행 요약**에서 모든 단계가 "성공"인지 본다.
2. 원본이 바뀌지 않았는지 SHA-256을 확인한다. 값은 `bfa894af00c08907c19f1ab549c89d625981a31b4dd737a313e0a32caff237ee`이어야 한다.
   - macOS·Linux: `shasum -a 256 data/raw/brca_metabric_clinical_data.tsv`
   - Windows: `certutil -hashfile data\raw\brca_metabric_clinical_data.tsv SHA256`
   - `R/08_seeun_week3_parametric_checks.R`도 이 값을 자동으로 대조한다(`results/week3/seeun/seeun_w3_source_check.csv`, 사용한 도구는 `detail` 열). `sha256sum`·`shasum`으로 계산한 값이 다르면 원본이 바뀌었을 수 있어서 **실행을 멈춘다.** Windows에서 `certutil`로 계산한 값이 다르면 출력 형식 문제일 수도 있어서 **멈추지 않고 경고만 남긴다.** 이때는 위 명령으로 직접 확인한다.
3. `git status`에서 결과 파일이 "수정됨"으로 보이면 `git diff`로 원인을 구분한다.

| 보이는 차이 | 원인 | 계산 문제인가 |
|---|---|---|
| `sessionInfo.txt` | 실행 환경 기록 | 아니다 |
| PNG 그림 | 그래픽 장치에 따른 바이트 차이 | 아니다 |
| CSV 숫자의 마지막 자릿수(상대 오차 약 10⁻¹¹ 이하) | 플랫폼·패키지 버전에 따른 부동소수점 차이 | 아니다(반올림 값·해석 동일) |
| Windows에서 CSV 줄바꿈 | 1·2주차 스크립트의 `write.csv`가 CRLF로 저장한다. 3주차 스크립트(07·08·09)는 `file(path, "wb")`로 LF 저장이라 해당하지 않는다. `git add --renormalize .` 후 사라지면 줄바꿈 차이다 | 아니다 |
| 그 밖의 숫자 차이 | 코드·데이터 변경 | **확인 필요** |

## 4. 분석 대상자

원본 2,509명 → 시간·사건 확인 1,981명 → 시간 > 0 1,980명 → 림프절 유효 1,904명 → 기본 보정변수 완전 **1,815명(사망 1,041명, 중도절단 774명)**. 모든 주 분석과 모형 비교는 이 1,815명으로 한다. 단계별 근거는 [`docs/analysis_plan.md`](analysis_plan.md) 4절, 대조 결과는 `results/week3/seeun/seeun_w3_selection_flow_check.csv`에 있다.

## 5. 최종 통합 확인 기록

[3주차 최종 통합 실행·결과 대조](FINAL_INTEGRATION.md)에 기준 main 커밋, 실행 환경, 20단계 실행 결과, 원본·CSV 대조 범위를 기록한다. 개별 운영체제의 실행과 병합 후 실행은 구분한다.
