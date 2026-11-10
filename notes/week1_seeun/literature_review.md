# 선행연구 요약 (1주차 · 세은)

> ⚠️ 서지 정보(권·쪽수)와 본문 수치는 **발표에 인용하기 전에 원문으로 다시 확인**한다. 이 문서는 근거의 방향과 우리 자료와의 차이를 정리한 초안이다.

## 1. Curtis C, et al. (2012). The genomic and transcriptomic architecture of 2,000 breast tumours reveals novel subgroups. *Nature*, 486, 346–352.
- 원문: <https://pmc.ncbi.nlm.nih.gov/articles/PMC3440846/>
- **내용:** METABRIC 원 연구. 영국·캐나다 기관의 원발성 유방암 약 2,000건을 대상으로 유전체 복제수와 발현을 통합해 10개 Integrative Cluster를 제시했다. 군집별로 질병특이 생존이 다르다고 보고했다.
- **우리가 사용할 근거:** 자료 출처와 코호트 설명(장기 추적, 임상정보 포함).
- **우리 자료와의 차이:**
  - 원 연구의 핵심은 분자 아형이고, 림프절은 보정 요인 중 하나였다. 우리는 **림프절 개수가 주 설명변수**다.
  - 원 연구는 주로 **질병특이 생존**을 사용했다. 우리는 **모든 원인 사망**을 사건으로 쓴다.
  - 현재 cBioPortal 배포본은 2,509명이고 추적이 연장되어 원 논문의 분석 대상 수와 같지 않다(data/README 참고).

## 2. Pereira B, et al. (2016). The somatic mutation profiles of 2,433 breast cancers refines their genomic and transcriptomic landscapes. *Nature Communications*, 7, 11479.
- **내용:** METABRIC 코호트를 확장해 2,433명의 체세포 돌연변이를 분석했다. 현재 cBioPortal `brca_metabric`의 2,509명 규모와 연장된 임상 추적이 이 확장판과 이어진다.
- **우리가 사용할 근거:** 배포 자료의 표본 수(약 2,500명)와 생존정보가 일부 환자에게만 있는 이유를 설명하는 출처.
- **우리 자료와의 차이:** 돌연변이 분석이 목적이므로 임상 예후 인자를 해석할 근거로는 쓰지 않는다.

## 3. Carter CL, Allen C, Henson DE. (1989). Relation of tumor size, lymph node status, and survival in 24,740 breast cancer cases. *Cancer*, 63(1), 181–187.
- **내용:** 미국 SEER 자료 24,740건에서 양성 림프절 수가 늘수록(0개, 1–3개, 4개 이상 등) 5년 생존율이 단계적으로 낮아졌다. **종양 크기와 림프절 상태는 서로 독립적이며 더해지는 예후 인자**로 작용했다.
- **우리가 사용할 근거:**
  - 림프절 개수 집단을 구분하는 근거 (0 / 1–3 / 4–9 / 10개 이상과 같은 단계형 구분).
  - 종양 크기를 보정변수로 함께 넣는 근거 (림프절 효과가 크기로 설명되지 않음).
- **우리 자료와의 차이:** 인구집단 등록 자료이고, 생존율을 표로 비교했다(회귀모형 아님). 수용체(ER/PR/HER2)와 치료 정보가 없어서 보정 범위가 우리보다 좁다.

## 4. (보조) Galea MH, Blamey RW, Elston CE, Ellis IO. (1992). The Nottingham Prognostic Index in primary breast cancer. *Breast Cancer Research and Treatment*, 22(3), 207–219.
- **내용:** NPI = 0.2 × 종양 크기(cm) + 림프절 단계(1–3) + 등급(1–3).
- **우리가 사용할 근거:** NPI를 림프절과 함께 모형에 넣지 않는 이유. NPI 안에 림프절과 크기, 등급이 이미 들어 있어서 중복 보정이 된다.

## 우리 연구에서의 위치
- 림프절이 예후 인자라는 사실은 이미 확립되어 있다(1·3번). 그래서 우리 연구의 기여는 새로운 사실을 발견하는 데 있지 않다. 대신 **장기 추적 공개 코호트에서 수용체 상태까지 보정해도 개수 집단별 위험 차이가 유지되는지**를 수업의 생존분석 절차(KM → log-rank → 모수모형 → Cox → 진단)로 확인하는 데 있다.
- 추적이 길어서(최대 약 355개월) **림프절 효과가 시간에 따라 약해질 가능성**이 있다. 그래서 비례위험 진단을 가설 목록에 포함한다(hypotheses.md 참고).
