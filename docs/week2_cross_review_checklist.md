# 2주차 교차 검토와 완료 기준

- 기록일: 2026-11-10
- 관련 이슈: [2주차 분석·교차 검토](https://github.com/jodkeun-dotcom/Biostatistics/issues/2)
- 범위: 교차 검토·후속 수정·관련 PR 병합과 병합된 main의 통합 실행 확인을 기록한다. 공동 회의 개최와 3주차 상세 진단은 미완료로 구분한다.
- 최종 통합 확인 기준: main `e0ff2f9c7b372560d9acfdb377ac23b820f4abfb`.

## 1. 교차 검토

| 검토자 → 담당자 | 확인 내용 | 완료 근거 |
|---|---|---|
| 영아 → 세은 | 공통 표본 1,815명·사망 1,041명·중도절단 774명, 개월 단위, 모수모형 CSV 재현 | [PR #8 최초 검토](https://github.com/jodkeun-dotcom/Biostatistics/pull/8#issuecomment-6766449377), `62e9644`; [후속 재리뷰·Windows 조합 실행](https://github.com/jodkeun-dotcom/Biostatistics/pull/8#issuecomment-6766950359), `425ef96`; [PR #10 실제 Windows 줄바꿈·원본 검증](https://github.com/jodkeun-dotcom/Biostatistics/pull/10#issuecomment-6767006903) |
| 세은 → 조은 | 기준군, HR·95% CI, 전체·변수별 검정 자유도, Cox 테스트와 결과 재현 | [PR #9 리뷰](https://github.com/jodkeun-dotcom/Biostatistics/pull/9#pullrequestreview-5841235635), 검토 커밋 `c8d6d75` |
| 조은 → 영아 | 사건 수·시간 단위, 60/120개월 KM·CI·위험집단, 중앙생존기간, log-rank·Holm, CSV와 그림 | [PR #11 승인 리뷰](https://github.com/jodkeun-dotcom/Biostatistics/pull/11#pullrequestreview-5841492096), 검토 커밋 `506d14b` |

- [x] 영아 → 세은 교차 검토 완료.
- [x] 세은 → 조은 교차 검토 완료.
- [x] 조은 → 영아 교차 검토 완료.

위 커밋은 최초 교차 검토 당시 버전이다. 후속 수정은 PR #8 `425ef96`에서 재검토·승인했고, PR #9 `e71d595`의 라벨·실행 안내 보완 및 PR #11 `5d4a681`의 반올림 문구 정정을 확인했다. 세 분석 PR은 모두 병합됐으며 아래 main 통합 검증도 완료했다. 영아의 PR #8 후속 재리뷰도 같은 `425ef96` 기준 확인이며, 1절 근거 링크에 함께 기록했다.

## 2. 확인된 완료 기준

- [x] 세 사람의 코드·표/그림·해석이 각 PR에 공유됐다.
- [x] 공통 주 표본은 **1,815명·사망 1,041명·중도절단 774명**이다.
- [x] 사건은 모든 원인 사망 1, 마지막 추적 시 생존은 중도절단 0, 시간은 진단 후 개월로 통일했다.
- [x] 림프절 집단은 0 / 1–3 / 4–9 / 10+개이며 기준군은 0개다. N 병기를 재구성하지 않았다.
- [x] 공유된 표·그림의 집단 순서·시간 단위·사건 정의와 보정 모형의 기준 수준을 대조했다.
- [x] 같은 표본에서 모형을 비교하며, 기본 보정변수는 나이·종양 크기·등급·ER/PR/HER2로 맞췄다.
- [x] Cox의 부분우도 AIC와 모수모형의 전체우도 AIC를 함께 순위 매기지 않는다.
- [x] KM·log-rank는 보정 전 비교, Cox의 림프절 조건부 공동 LR 검정은 주 검정으로 구분했다.
- [x] 전체·개별 계수·변수별 공동 검정을 구분하고 실제 산출한 p값을 기록했다.
- [x] 사후 6개 쌍 비교는 전체 log-rank 유의 시 시행하고, 6개 p값을 한 묶음으로 Holm 보정했다.
- [x] 1,904명 보조 KM·log-rank를 1,815명 주 분석과 별도 파일·표본 수로 보고했다.
- [x] 아직 시행하지 않은 시간 효과·ER 상호작용·상세 잔차 진단은 완료 결과로 표시하지 않았다.
- [x] 3주차 가정 위반·이상값·결측 관련 후속 확인 내용을 PR 댓글과 결과 문서에 남겼다.

### 재현 확인 범위

- 조은 Cox: `tests/test_week2_cox.R` PASS. 같은 ID·기준군·검정 자유도, 직접 LR 계산, 행 순서·contrast 옵션 불변성 확인.
- 세은 모수모형: 코드 재실행에서 CSV 7개 재현. 시간비와 HR 척도 및 동일한 기본 보정 Cox 결과 대조.
- 영아 KM: `tests/test_week2_km.R` PASS. KM 곱셈공식·관측/기대 사망 합·Holm 직접 계산과 대조하고 그림 2개 확인.
- **실행 환경별 수치 차이를 구분한다.** 조은·세은의 macOS 확인에서는 KM CSV 일부의 마지막 자릿수 차이가 상대 오차 1e-12 이내였다. 영아의 Windows main 확인에서는 KM CSV 11개는 동일했고 Cox CSV 6개에 최대 상대 오차 **1.3×10⁻¹¹**가 보고됐다. ‘모든 환경에서 1e-12 이내’로 일반화하지 않는다. 보고된 차이는 약 10⁻¹¹ 수준의 마지막 자릿수 차이이며 반올림 수치와 해석은 같다.
- 실행 환경 기록·그래픽 장치에 따른 파일 차이, 줄바꿈 차이, 실제 숫자 차이는 구분한다. 위 오차는 이번 검증에서 관찰된 값이며 향후 모든 실행의 고정 허용오차로 정한 것은 아니다.

## 3. 통합·병합 확인과 남은 항목

- [x] PR #8·#9·#11 코드를 조합한 로컬 작업 폴더에서 6단계 통합 실행 성공 확인. 영아의 Windows 조합 실행 검토도 기록돼 있다.
- [x] 분석 PR #8·#9·#11과 줄바꿈 설정 PR #10의 실제 병합 상태 확인.
- [x] **병합된 main에서 macOS·Windows 양쪽 통합 실행 확인.** 영아의 실제 Windows main 실행은 [이 리뷰](https://github.com/jodkeun-dotcom/Biostatistics/pull/12#issuecomment-6767238476), 세은의 독립적인 macOS 실행은 [이 리뷰](https://github.com/jodkeun-dotcom/Biostatistics/pull/12#pullrequestreview-5841709846)에서 확인했다. 조은은 해당 커밋의 R 코드·테스트 12개를 GitHub에서 가져온 별도 임시 폴더에서 원본의 Git blob SHA가 같은지 확인한 뒤 실행했다. 기존 작업 폴더의 혼합 버전에 의존하지 않았다.
- [x] `R/run_all.R`의 전처리·전처리 테스트 2개·KM·모수모형·Cox 6단계가 건너뜀 없이 성공.
- [x] main의 `tests/test_week2_cox.R`, `tests/test_week2_km.R`도 각각 PASS.
- [ ] **30~40분 공동 회의를 실제로 진행하고**, 다른 결과의 원인과 합의 내용을 회의록으로 남긴다. 개최 여부는 확인되지 않았다.
- [ ] 3주차 상세 잔차·함수 형태·영향력 진단 및 필요한 시간 효과·모형 보완을 수행한다. 후속 과제 기록만 완료했고 실제 수행은 남아 있다.

### 회의에서 확인할 내용 — 준비 안건이며 회의 완료 기록 아님

1. 무보정 → 기본 보정 → 치료 추가에 따른 HR 변화는 같은 표본에서 고려하는 변수가 달라진 결과임을 확인한다.
2. 지수·와이블·Cox는 가정이 다르므로 추정치 차이를 설명하고, HR이 비슷하다는 이유만으로 모형 가정을 입증하지 않는다.
3. KM과 모수모형의 60/120개월 생존확률 차이 및 후반 위험집단 감소를 확인한다.
4. 1,815명 주 분석과 1,904명 보조 분석의 대상 차이를 확인한다.
5. 일정한 HR 해석의 제한과 3주차 시간 효과·잔차 진단의 담당·결과물을 정한다.

## 4. 후속 진단 기록

- **비례위험 위반 신호:** 기본 보정 Cox의 `cox.zph` 림프절 p=0.00864, GLOBAL p=2.63e-29. 일정한 HR이라는 최종 해석을 보류하고 잔차 그림·사전 지정 60개월 전후 시간 효과를 확인한다.
- **함수 형태·영향력:** 나이·종양 크기의 함수 형태와 dfbetas 등 상세 진단은 3주차에 확인한다.
- **CSV 저장 자릿수 통일(3주차 통합 담당: 영아):** Cox·KM의 전체 정밀도 출력은 플랫폼·버전에 따라 마지막 자릿수 차이를 만든다. 공유용 CSV의 유효숫자·p값 과학적 표기와 비교 허용오차 규칙을 공동으로 정한다(예: `signif(x, 10)`은 검토 후보이며 아직 확정·적용하지 않음). 모형 적합과 계산용 객체의 정밀도는 유지하고, 작은 p값을 소수점 반올림으로 0으로 만들지 않는다. 이는 `.gitattributes`로 해결되는 줄바꿈 문제와 별개다.
- **CSV LF 저장(필요 시 3주차 별도 변경):** 영아의 [실제 Windows 검증](https://github.com/jodkeun-dotcom/Biostatistics/pull/10#issuecomment-6767006903)에 따르면 파일 경로로 쓰는 `write.csv(..., eol="\n")`만으로는 LF 출력이 보장되지 않는다. 구현 시 바이너리 모드 연결 `file(path, "wb")`로 쓰고 연결을 닫으며 실제 바이트·원본 보존·재실행 결과를 검증한다. 이번 문서 수정에서 생성 코드를 바꾸지는 않았다.
- **후반 추정:** 림프절 10개 이상 집단은 120개월 위험집단 13명·180개월 2명으로 후반 추정의 불확실성을 명시한다.
- **중복 의심·결측:** 임상 7개 열이 일치한 MB–MTS-T 18쌍·MB–MB 1쌍의 기록은 공통 표본에 포함되지 않았다. 동일 환자로 확정하거나 서로 값을 옮기지 않는다.
- 근거: [PR #8 모형 해석 검토](https://github.com/jodkeun-dotcom/Biostatistics/pull/8#pullrequestreview-5841232326), [PR #9 Cox 결과](https://github.com/jodkeun-dotcom/Biostatistics/pull/9), [PR #5 중복 의심 정정 승인](https://github.com/jodkeun-dotcom/Biostatistics/pull/5#pullrequestreview-5841238372).

## 5. 최종 확인한 PR 상태

| PR | 작업 | 확인 상태 |
|---|---|---|
| [#8](https://github.com/jodkeun-dotcom/Biostatistics/pull/8) | 세은 모수모형·통합 실행 | `425ef96` 후속 수정 승인 및 병합 완료 |
| [#9](https://github.com/jodkeun-dotcom/Biostatistics/pull/9) | 조은 Cox | `e71d595`까지 병합 완료 |
| [#10](https://github.com/jodkeun-dotcom/Biostatistics/pull/10) | 줄바꿈·원본 바이트 보존 설정 | `8aeaea0` 후속 수정 승인 및 병합 완료 |
| [#11](https://github.com/jodkeun-dotcom/Biostatistics/pull/11) | 영아 KM·log-rank | `5d4a681` 문구 수정 포함 병합 완료 |

후속 승인 근거: [PR #8](https://github.com/jodkeun-dotcom/Biostatistics/pull/8#pullrequestreview-5841617830), [PR #10](https://github.com/jodkeun-dotcom/Biostatistics/pull/10#pullrequestreview-5841542534). PR #11은 기존 승인 후 계산 변경 없이 반올림 설명을 정정했다.

## 6. main 통합 실행 기록

- 기준 main: `e0ff2f9c7b372560d9acfdb377ac23b820f4abfb`.
- 조은은 GitHub의 해당 커밋에서 R 코드·테스트 12개를 가져오고 원본 TSV의 Git blob SHA를 대조한 별도 임시 폴더에서 실행했다.
- **macOS·Windows 모두 main에서 6단계 성공·건너뜀 없음이 확인됐다.** 아래는 각 검증자의 확인 범위를 구분한 기록이다. 조은이 직접 Windows를 실행했다고 뜻하지 않는다.

| 검증자 | 환경 | main 실행 확인 | 근거 |
|---|---|---|---|
| 조은 | macOS R 4.6.1 / survival 3.8-12 | `run_all.R` 6단계 성공, week2 Cox·KM 테스트 각각 PASS | 이 문서의 직접 실행 기록 |
| 세은 | macOS, 독립 실행 | 같은 main에서 `run_all.R` 6단계 성공. KM CSV 마지막 자릿수 차이는 상대 오차 1e-12 이내 | [PR #12 리뷰](https://github.com/jodkeun-dotcom/Biostatistics/pull/12#pullrequestreview-5841709846) |
| 영아 | 실제 Windows R 4.5.3 / survival 3.8-6 | 같은 main에서 `run_all.R` 6단계 성공·건너뜀 없음, week2 Cox·KM 테스트 각각 PASS, 원본 SHA-256 일치 | [PR #12 Windows 리뷰](https://github.com/jodkeun-dotcom/Biostatistics/pull/12#issuecomment-6767238476) |

### 영아의 Windows 결과 대조 기록

아래는 영아가 줄바꿈을 정규화한 후 커밋된 main과 비교해 보고한 결과다.

| 비교 대상 | 확인 결과 |
|---|---|
| `results/week1/` CSV 13개 | 동일 |
| 세은 CSV 7개 | 동일 |
| 영아 KM CSV 11개 | 동일 |
| 조은 Cox CSV 6개 | 문자열 열 동일, 숫자 마지막 자릿수 차이. 최대 상대 오차 **1.3×10⁻¹¹**(`cox_term_LR_tests.csv`) |
| sessionInfo 2개·세은 PNG 2개 | 실행 환경·그래픽 장치에 따른 파일 차이 |

- `.gitattributes`는 저장소·체크아웃의 줄바꿈을 지정하지만 R의 CSV 출력 자체나 부동소수점 출력 정밀도를 바꾸지 않는다. 줄바꿈·실행 환경·수치 마지막 자릿수 차이와 실제 계산 차이를 구분한다.
- 코드에서 LF 출력을 보장하는 변경과 CSV 저장 자릿수 통일은 4절의 3주차 검토 과제로 남긴다.
- 통합 실행 성공은 비례위험 가정 위반 해결, 공동 회의 개최 또는 3주차 분석 완료를 뜻하지 않는다.

## 7. PR #12 리뷰 반영 기록

- 세은·영아의 리뷰에 따라 영아의 후속 교차 검토·PR #10 Windows 검증 링크를 추가했다.
- 세은의 독립 macOS 실행과 영아의 실제 Windows main 실행·결과 비교를 검증자별로 구분했다.
- macOS KM의 1e-12 이내 차이와 Windows Cox의 최대 1.3×10⁻¹¹ 차이를 구분해 기록했다.
- CSV 저장 자릿수 통일·Windows LF 출력 구현을 3주차 후속 항목으로 기록했으며 이번 PR에서 분석 코드·원본·수치를 변경하지 않았다.
