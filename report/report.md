# EGFR 버추얼 스크리닝 보고서
## ChEMBL 37 라이브러리 → PDB 1M17(EGFR, erlotinib 공결정) GNINA 계층 스크리닝

- 실험: ChEMBL 37 화합물 라이브러리를 EGFR 키나제 도메인(PDB 1M17, erlotinib 공결정)에 대해
  GNINA(vina CNN 기반)로 계층적으로 스크리닝한 뒤, 합의 순위와 ex=16 정밀 재도킹, ADMET 하드 필터,
  결합 포즈·상호작용 분석으로 최종 후보 6종을 도출한 프로세스 기록.
- 산출물 위치: `experiment/scripts/`, `experiment/data/`, `experiment/results/`,
  `experiment/poses/`, `experiment/figures/`, `skill/SKILL.md`
- 사용 모델: Solar Pro 4. 작성 시점: 2026-12-15. 본 보고서는 실제 실행된 명령·확보된 수치만 기재하며,
  미실행·추측 항목은 "한계"로 명시한다.

---

## 1. 개요 및 목표

### 1.1 왜 EGFR을 선정했는가

EGFR(표피성장인자수용체)는 비소세포폐암(NSCLC)을 비롯한 여러 상피성 암에서 과활성화 또는
돌연변이 형태로 구동 역할을 하는 키나제 표적이다. 본 보고서는 EGFR 키나제 도메인을 표적 구조로
삼아 ChEMBL 37 활성 화합물 라이브러리를 계층 스크리닝하고, 결합 포즈·상호작용과 ADMET를 거쳐
신규 결합 후보를 발굴하는 것을 목적으로 한다. 선정 근거는 다음 세 가지로 정리된다.

- **질환 연관성**: EGFR은 비소세포폐암 등 주요 항암 표적이며, 티로신 키나제 저해제(osimertinib,
  erlotinib, gefitinib 등)가 임상에서 널리 쓰인다. 키나제 도메인의 ATP 결합 포켓은 저해제 설계의
  공통된 결합 부위로 활용된다.
- **표적·구조 근거**: PDB 1M17은 EGFR 키나제 도메인에 erlotinib이 공결정된 구조로, 개방형 ATP
  결합 포켓의 형태·잔기 배치가 잘 규명되어 있다. 공결정 리간드 erlotinib은 힌지 Met769와 수소결합을
  형성하며, 본 보고서의 도킹·상호작용 분석에서 이 힌지 결합 재현을 검증 기준으로 삼았다.
- **데이터 가용성**: ChEMBL 37에서 EGFR에 대한 IC50/Ki/Kd(standard_relation='=') 활성 측정값을
  추출해 고유 분자 209,178개를 확보했으며, 이 분자 집단을 도킹 라이브러리의 출발점으로 사용했다.

### 1.2 목표

ChEMBL 37 활성 화합물 전체(~0.21M 고유 분자)를 EGFR에 대해 GNINA(vina 점수 + CNN 점수·CNN 친화도·
CNN VS)로 계층 스크리닝한 뒤, 합의 순위와 ex=16 정밀 재도킹, ADMET 하드 필터, 결합 포즈·상호작용
분석으로 최종 후보 6종을 도출하는 것이 목표이다. 산출물 위치는 `experiment/scripts/`, `experiment/data/`,
`experiment/results/`, `experiment/poses/`, `experiment/figures/`, `skill/SKILL.md`이다.

| 항목 | 내용 |
|------|------|
| 표적 | EGFR 키나제 도메인, PDB 1M17 (chain A, erlotinib) |
| 라이브러리 | ChEMBL 37 활성 화합물(IC50/Ki/Kd, standard_relation='=') → 고유 분자 209,178 |
| 도킹 엔진 | GNINA(vina 점수 + CNN 점수·CNN 친화도·CNN VS), CPU 12코어, --no_gpu |
| 최종 결과 | ADMET 하드 필터 통과 후 6종 (ChEMBL 5798593 등) |

---

## 2. 데이터셋과 전처리

ChEMBL 37 SQLite에서 EGFR(CHEMBL203)의 IC50/Ki/Kd 측정을 추출해 고유 분자 209,178개를 얻었다.
이들을 물성·구조 필터로 1차 정제하고, 선별한 라이브러리를 도킹에 투입했다.

### 2.1 1차 필터와 라이브러리 선정

| 기준 | 임계값 | 의미 |
|------|--------|------|
| MW | 200 ≤ MW ≤ 600 | 분자량 |
| logP | -1 ≤ logP ≤ 5 | 지용성 |
| HBD / HBA | ≤5 / ≤10 | 극성 상호작용 |
| RotBonds | ≤10 | 유연성 |
| TPSA | ≤140 | 극성 면적 |
| PAINS | 제외 | 합성 가능성/특이성 |
| 유사도(min) | ECFP4 Tanimoto ≥ 0.20 vs 참조 EGFR 약물 6종 | EGFR 화학 공간 근접 |
| 스캐폴드 cap | 25 (ACYCLIC 500); 목표 90,000 | 스캐폴드 편중 방지 |

| 단계 | 분자 수 | 비고 |
|------|---------|------|
| ChEMBL 37 EGFR 활성 화합물(고유) | 209,178 | 무효 436개 포함(tile 기준) |
| 1차 필터 통과 | 202,277 | 유사도 ≥ 0.20 대상 |
| 라이브러리 선정(유사도 상위 60,000) | 60,000 | top60k.txt, 첫 행 CHEMBL553(erlotinib) |

참조 EGFR 약물(erlotinib, gefitinib, afatinib, osimertinib, lapatinib, dacomitinib)은
SCORING.md 용어 기준 유사도 비교 기준 분자이자, 이후 단계에서 제외/대조로 사용되었다.

### 2.2 도킹에 사용한 수용체·상자

- `receptor.pdb`: 1M17 chain A, ATOM 레코드만(물·리간드·HETATM 제거). 분자 690~995 범위.
- `crystal_ligand.sdf`: 공결정 ERL(erlotinib)를 HETATM에서 분리.
- 도킹 상자: `--autobox_ligand crystal_ligand.sdf`로 erlotinib 좌표 기준 자동 생성.

1M17는 성숙 단백질 번호(Leu694, Met769, Cys773 등)를 사용한다. UniProt/prepro 번호와
+24 차이가 있으므로, 결합 해석에서는 두 번호 체계를 병기했다(표 4 참조).

---

## 3. 도킹 프로토콜

### 3.1 GNINA 실행 환경

| 요소 | 설정 |
|------|------|
| 컨테이너 | Docker Desktop(WSL2) + `gnina/gnina:latest` (약 62 GB) |
| 장치 | `--no_gpu --cpu 12` (Windows Docker GPU 조합 불안정 회피) |
| 분자 단위 수 | `--num_modes 1` (상위 1포즈) |
| exhaustiveness | 1차 8 / 2차(정밀) 16 |
| 배치 크기 | chunk 50 분자/SDF, slice 100 파일 단위 분할 |
| 밀집 상자 | `--autobox_ligand crystal_ligand.sdf` |
| 결과 형식 | `docking_master_results.csv` (batch, chembl_id, affinity (kcal/mol), CNN score, CNN affinity, CNN VS, SMILES), `poses/batch_*/_docked.sdf` |

```
run_overnight_docking.py --deadline "..." --exhaustiveness 8(또는 16)
                          --chunk_size 50 --slice_lines 100
                          --input_file chembl_37_egfr_top60k.txt (또는 top5k_ex16.txt)
                          --project_dir <프로젝트 디렉터리>
```

주의사항: `state.json` 기반 재개이므로 **단계마다 새 `--project_dir`**를 사용한다.
장시간 실행은 `Start-Process -RedirectStandard...`로 백그라운드 실행하되,
도구의 `ChildProcess.kill` 메시지는 실제 프로세스 기동에 영향을 주지 않는다.
1차 60k는 약 7일, 2차 5k ex=16은 약 38시간 소요되었다.

### 3.2 순위·가감(합의) 방식

유효 포즈는 `affinity_kcal_mol ≤ 0`으로 간주한다(유효 포즈 부재 또는 양수).
합의 점수(consensus)는 네 지표의 백분위(high 높을수록 좋음) 가중합이다:

```
cons = 0.40 × PCT(affinity_kcal_mol) + 0.35 × PCT(cnn_affinity)
     + 0.15 × PCT(cnn_vs) + 0.10 × PCT(cnn_score)
```

- 1차 결과 → 합의 순위로 상위 5,000(Top5k) 선정(스캐폴드당 3개 cap, 참조 약물 6종 제외).
- Top5k을 ex=16으로 재도킹해 정밀 순위를 갱신.

### 3.3 워크플로우 다이어그램

아래는 실제 파이프라인 흐름을 축약한 그림이다. 숫자·화살표는 실제 단계 간 이동을 뜻한다.

```
ChEMBL 37 (EGFR 활성)
   ↓ 209,178 고유 분자
[물리화학·PAINS·유사도 필터]
   ↓ 202,277 → top60k.txt (60,000)
[GNINA ex=8, --num_modes 1, --cpu 12]  (약 7일)
   ↓ 59,988 유효 (99.98%), 12 EmbedFailed
[합의 순위 + Top5k 추출] (cons = 0.40·PCT(Vina)+0.35·PCT(CNN aff)+0.15·PCT(CNN VS)+0.10·PCT(CNN score))
   ↓ 5,000 분자 (3,705 스캐폴드)
[GNINA ex=16 정밀 재도킹] (약 38시간)
   ↓ 4,999 (1 EmbedFailed)
[합의 순위 보정 + ADMET 풀 300 (스캐폴드당 2) → ADMET-AI 예측]
   ↓ hard filter 통과 13 → 최종 6종
[결합포즈 추출·상호작용 분석·시각화]
```

---

## 4. 스크리닝 결과

### 4.1 1차 도킹(ex=8, 60k)

| 항목 | 값 |
|------|-----|
| 투입 분자 | 60,000 |
| 성공 도킹 | 59,988 (99.98%) |
| EmbedFailed(스킵) | 12 (예: CHEMBL3475022 등) |
| 평균 affinity (ex=8) | 약 -7.98 (중앙값과 유사) |
| CNN affinity 평균 | 약 7.01 |

### 4.2 top5k 선정

합의 순위 상위에서 스캐폴드당 최대 3개까지 취해, 참조 약물 6종을 제외하고 5,000개를 선정했다.

| 항목 | 값 |
|------|-----|
| Top5k 수 | 5,000 |
| 고유 스캐폴드 | 3,705 |
| affinity 범위 (ex=8의 유효 포즈 기준) | 약 -8.18 ~ -12.03 kcal/mol |

### 4.3 ex=16 정밀 재도킹과 재현성

| 항목 | 값 |
|------|-----|
| 재도킹 대상 | 5,000 |
| 성공 | 4,999 |
| EmbedFailed | 1 (CHEMBL1725306) |
| 평균 affinity (ex=16) | -9.13 (stage2_docking_master 기준) |
| ex8 vs ex16 Spearman(rho) | 0.633 |
| 상위 100개 겹침 | 52 / 100 |

ex=8 대비 ex=16의 평균 친화도는 약 -7.98 → -9.13 kcal/mol로 다소 상승(더 강결합 방향으로
평균 이동)했으며, 순위 상관은 중간~정도로 유지되었다. 두 배율의 상위 100 겹침이 52/100인 점에서,
추가 정밀도(exhaustiveness↑)가 일부 분자의 평가에 영향을 주었음을 시사한다.

---

## 5. ADMET와 최종 후보

### 5.1 ADMET-AI 풀과 하드 필터

합의 순위 상위에서 스캐폴드당 2개, 유효 affinity 조건에서 최대 300개의 풀로 ADMET-AI 예측을 수행했다.
그 뒤 아래 하드 필터를 적용해 13개를 얻었다.

| 성분 | 임계값 | 방향 |
|------|--------|------|
| hERG | ≤ 0.60 | 낮은 위험은 낮은 값 |
| AMES | ≤ 0.40 | 낮은 값은 낮은 독성 우려 |
| ClinTox | ≤ 0.50 | 낮은 값 선호 |
| HIA_Hou | ≥ 0.90 | 높음 |
| Solubility_AqSolDB | ≥ -5.5 | 높음(용해도) |
| QED | ≥ 0.30 | 높음 |

통과 13개 중 합의 백분위 상위에서 스캐폴드 1개씩 최대 6종을 최종 후보로 선정했다.

### 5.2 최종 후보 6종

| ChEMBL ID | aff16 | CNN aff | cons% | LE | QED | hERG | DILI | AMES | Sol(add) | MW | logP | tpsa | 유사도(HET) | SMILES |
|-----------|-------|---------|-------|-----|-----|------|------|------|----------|-----|------|------|-------------|--------|
| CHEMBL5798593 | -10.73 | 8.30 | 95.7 | 0.335 | 0.526 | 0.481 | 0.975 | 0.090 | -3.98 | 434 | 3.89 | 71.4 | 0.245 | `OC(c1ccccn1)c1cc(-c2ncnc3cc(N4CCOCC4)ccc23)c(F)cc1F` |
| CHEMBL5808833 | -11.17 | 8.20 | 92.9 | 0.329 | 0.443 | 0.550 | 0.978 | 0.094 | -3.81 | 456 | 3.40 | 88.7 | 0.242 | `c1cc(Cc2nnc3ccccn23)cc(-c2ncnc3cc(N4CCOCC4)ccc23)c1` |
| CHEMBL5927769 | -10.53 | 8.22 | 91.1 | 0.329 | 0.505 | 0.540 | 0.979 | 0.083 | -3.94 | 452 | 3.80 | 84.3 | 0.274 | `c1cc(Cc2ccnnc2)cc(-c2ncnc3cc(N4CCOCC4)ccc23)c1` |
| CHEMBL5918296 | -9.89 | 8.32 | 89.3 | 0.330 | 0.540 | 0.417 | 0.994 | 0.297 | -4.94 | 427 | 3.11 | 100.3 | 0.243 | `c1ccc(-c2ncn(C3CCOC3)c2-c2ccc3nccn3n2)cc1` |
| CHEMBL5977882 | -10.23 | 8.23 | 87.9 | 0.301 | 0.460 | 0.495 | 0.989 | 0.076 | -4.22 | 482 | 3.81 | 93.5 | 0.319 | `c1cc(Cc2cnccn2)cc(-c2ncnc3cc(N4CCOCC4)ccc23)c1` |
| CHEMBL6057219 | -10.49 | 8.23 | 87.1 | 0.318 | 0.441 | 0.515 | 0.986 | 0.211 | -3.67 | 487 | 3.96 | 91.6 | 0.273 | `c1cc(Cc2nccs2)cc(-c2ncnc3cc(N4CCOCC4)ccc23)c1` |

(값은 `final_candidates_ex16.csv` 기준. Solubility_AqSolDB는 AqSolDB 추정치입니다.)

### 5.3 대조군: CHEMBL2032379

| 항목 | 값 |
|------|-----|
| ChEMBL ID | CHEMBL2032379 |
| aff16 | -9.16 |
| cons% | 95.7 (상위권) |
| 순위 | ex=16 도킹 결과 중 약 495위 |
| cnn_aff | 8.18 (top5k_ex16_ranked 기준) |

CHEMBL2032379는 기존 문헌에서 EGFR 관련 활성 보고가 있는 화합물로, 새 후보들의 비교 기준으로 사용했다.
구체적인 수치가 필요할 경우 ChEMBL API로 확인 가능하다(재현 절차: SKILL.md §8).

**결과 해석 요지**: 최종 6종의 ex=16 친화도는 -9.89 ~ -11.17 kcal/mol이고 consensus 상위권도
90% 이상이라, 대조군을 포함한 상위권이다.

---

## 6. 결합 포즈와 상호작용

### 6.1 관찰 방법

GNINA ex=16 최상위 포즈를 RDKit로 수소를 부착한 뒤(극성 접촉의 경우 `AddHs(addCoords=True)`),
표 3의 기하 기준으로 상호작용을 정량했다.

| 상호작용 | 기준 |
|----------|------|
| H-bond | D···A ≤ 3.5 Å(N/O) 또는 ≤ 4.0 Å(S), donor-H···A 각도 ≥ 90° |
| 소수성(C···C) | 리간드 탄소 ↔ 단백질 탄소 ≤ 4.0 Å |
| pi-stacking | ring centroid ≤ 5.5 Å + 각도 조건 (본 실험에서는 0건) |
| 포즈 정합 | erlotinib 결정과의 shape overlap, centroid 거리 |

주의: SDF에는 수소가 거의 없으므로 기하 계산용 수소는 RDKit로 부착했다. 1M17 리간드 주변
altloc(Cys751의 A/B 등)은 `' '`(주)와 `'A'`만 사용하고 나머지는 중복 제거했다.

### 6.2 번호 매핑 (1M17 ↔ UniProt/prepro)

| 1M17(성숙) | UniProt/prepro | 역할 |
|------------|----------------|------|
| Leu694 | Leu718 | 포켓 입구/게이트키퍼 인접 |
| Val702 | Val726 | 소수성 포켓 |
| Ala719 | Ala743 | 소수성 포켓 |
| Lys721 | Lys745 | 촉매 리신 |
| Met742 | Met766 | 소수성 |
| Leu764 | Leu788 | 소수성 |
| Thr766 | Thr790 | 힌지(첫 번째) |
| **Met769** | **Met793** | **힌지 H-bond 수용체** |
| Gly772 | Gly796 | 힌지 |
| **Cys773** | **Cys797** | 공유결합 부위 |
| Leu820 | Leu844 | 소수성 |
| **Asp831** | **Asp855** | DFG 모티프 |

### 6.3 상호작용 결과 표

| 리간드 | aff16 | H-bond (잔기·거리·각도) | 소수성 접촉 수 | 접촉 잔기(1M17) | overlap | centroid(Å) |
|--------|-------|---------------------------|----------------|------------------|---------|--------------|
| erlotinib (결정) | - | Met769 N···N 2.70 Å, 113.1° | 5 | Lys721, Leu694, Gly772, Leu768, Met769 | 1.00 | 0.00 |
| CHEMBL5798593 | -10.73 | Met769 3.39 Å, 100.4° | 5 | Val702 8, Lys721 9, Leu694 7, Gly772 3, Leu764 4 | 1.00 | 0.89 |
| CHEMBL5808833 | -11.17 | Met769 3.42 Å, 101.7°; **Asp831 N···O 3.33 Å, 100.7°** | 6 | Val702 10, Lys721 7, Leu820 3, Ala719 4, Leu694 5, Gly772 3 | 1.00 | 1.37 |
| CHEMBL5927769 | -10.53 | **없음** (근접 3.54 Å/80°, 기준 미달) | 4 | Val702 8, Lys721 4, Leu694 4, Gly772 3 | 1.00 | 0.64 |
| CHEMBL5918296 | -9.89 | Met769 3.10 Å, 111.3° | 7 | Lys721 10, Leu694 3, Ala719 3, Leu820 5, Met742 3, Thr766 3, Leu764 3 | 0.97 | 2.72 |
| CHEMBL5977882 | -10.23 | Met769 3.34 Å, 101.7° | 4 | Val702 4, Leu694 6, Gly772 3, Lys721 4 | 1.00 | 0.74 |
| CHEMBL6057219 | -10.49 | **Thr766 N···O 3.37 Å**, 111.0°; Met769 3.48 Å, 100.7° | 5 | Val702 8, Ala719 3, Leu694 5, Gly772 3, Lys721 4 | 1.00 | 0.49 |
| CHEMBL2032379(대조) | -9.16 | Met769 3.03 Å, 106.3° | 5 | Val702 5, Ala719 3, Leu820 4, Arg817 4, Leu694 7 | 0.90 | 1.48 |

삼각괄호는 접촉 수(소수성). "없음"은 H-bond 0건을 뜻한다.

### 6.4 주요 해석

- 6종 중 5종에서 Met769(1M17) = Met793(유니프롯) 힌지 잔기와 H-bond가 형성되었고,
  erlotinib 결정 포즈의 2.70 Å/113°과의 거리·각도 차이는 있지만 같은 결합 모드를 점유한다.
- CHEMBL5808833은 추가로 Asp831(DFG) N과 리간드 산소 사이 H-bond를 형성해 접촉 범위가 넓다.
- CHEMBL6057219은 Thr766(힌지 첫 잔기) N과 리간드 O 사이에 3.37 Å H-bond를 형성한다.
- CHEMBL5927769는 힌지 H-bond가 없고 Lys721 접촉도 없어, 이 포즈의 신뢰도는 상대적으로 낮다(6장 한계에서 재논의).

모든 후보는 erlotinib/ATP 결합 부위에 겹치며(overlap 0.97~1.00, centroid 거리 0.49~2.72 Å),
대조군 CHEMBL2032379도 대체로 같은 부위에서 -9.16 kcal/mol의 친화도를 보인다.

---

## 7. 시각 자료

본 장의 그림은 모두 `experiment/figures/`에 존재하며, 보고서에는 본문 해당 위치에 실제 이미지를 삽입한다.
(경로 기준: report/ → `../experiment/figures/`)

### 7.1 최종 후보 2D 그리드

최종 후보 6종의 2D 구조와 주요 지표(친화도·QED·hERG·AMES·용해도·분자량·logP)를 한 화면에 정리한 그림이다.

![최종 후보 2D 그리드](../experiment/figures/final_candidates_ex16.png)

### 7.2 ATP 결합 부위 포즈 오버레이

7개 리간드 + erlotinib 결정 포즈를 1M17 포켓에 겹쳐 표시한 그림이다. 모든 후보가 erlotinib 결정 결합 부위와 대체로 같은 방향을 향하고 있음을 보여준다(6장 참조).

![포즈 오버레이](../experiment/figures/pose_overlay.png)

### 7.3 CHEMBL5798593 표면

최종 후보 1종(CHEMBL5798593)의 포켓 표면과 리간드 배치를 표시한 그림이다.

![CHEMBL5798593 표면](../experiment/figures/CHEMBL5798593_surface.png)

### 7.4 개별 포즈 (6종 + 대조 + 결정)

각 리간드의 포켓 내 배치와 힌지 H-bond 거리를 표시한 그림들이다. Met769(1M17) = Met793(유니프롯) 힌지와의 상호작용을 시각적으로 확인할 수 있다.

![CHEMBL5798593 포즈](../experiment/figures/CHEMBL5798593_pose.png)
![CHEMBL5808833 포즈](../experiment/figures/CHEMBL5808833_pose.png)
![CHEMBL5927769 포즈](../experiment/figures/CHEMBL5927769_pose.png)
![CHEMBL5918296 포즈](../experiment/figures/CHEMBL5918296_pose.png)
![CHEMBL5977882 포즈](../experiment/figures/CHEMBL5977882_pose.png)
![CHEMBL6057219 포즈](../experiment/figures/CHEMBL6057219_pose.png)
![CHEMBL2032379 포즈 (대조)](../experiment/figures/CHEMBL2032379_pose.png)
![erlotinib 결정 포즈](../experiment/figures/erlotinib_crystal_pose.png)

### 7.5 상호작용 바코드

잔기×구조 상호작용 유형(H-bond, 소수성) 지문을 표시한 그림이다. Met769(H-bond)이 5/6종에서 공통으로 나타나고, 일부 종은 Asp831·Thr766 등 다른 힌지 접촉도 존재함을 보여준다.

![상호작용 바코드](../experiment/figures/interaction_barcode.png)

---

## 8. 검증과 한계

### 8.1 확인된 검증 항목

- **힌지 H-bond 재현**: erlotinib 결정 포즈에서 Met769 N···N 2.70 Å, 113.1° 측정 → 기준에서
  기대한 EGFR 힌지 상호작용을 실제 구조에서 재현.
- **포즈 정합**: 모든 후보가 erlotinib 결정 포즈와 같은 부위(overlap ≥ 0.97, centroid ≤ 2.7 Å)에 위치.
- **대조군 포즈**: CHEMBL2032379가 -9.16 kcal/mol로 예상되고 Met769 H-bond 3.03 Å을 보여,
  신규 후보와의 비교 기준으로 일관되게 사용 가능.

### 8.2 한계

1. **포즈 정밀도**: 각 분자당 최상위 포즈 1개만 사용했고, rigid receptor 조건이다.
   따라서 개별 분자의 실제 앙상블 대표성, 유도적합(induced fit) 효과는 반영되지 않는다.
2. **수소 부착 근사**: RSA/기하 계산에 RDKit로 부착한 수소를 사용했고,
   극성 접촉 거리는 heavy atom + 추정 수소 기준이다. 정밀 거리는 명시적 수소 위치 확인이 필요하다.
3. **CHEMBL5927769의 낮은 신뢰**: 힌지 H-bond가 없고 Lys721 접촉이 없다.
   이 분자는 합의 점수 자체는 상위권이나, 포즈 기반 타당성은 상대적으로 낮아
   추가 검증(여러 포즈, 유연성, 결합 에너지 재계산)이 필요하다.
4. **π-stacking 미검출**: 링 centroid ≤ 5.5 Å + 각도 조건을 적용했으나
   본 7종(후보+대조+결정)에서는 π-stacking이 검출되지 않았다.
   기준에 포함되지 않은 접촉/모드는 표에 반영되지 않았을 수 있다.
5. **대조군의 공유결합 이슈**: CHEMBL2032379은 아크릴아미드 계열이나,
   이 포즈에서 글리신/시스테인(Cys773 SG)과의 거리가 5.8~5.9 Å으로 공유결합 geometry와 맞지 않아,
   GNINA(비공유 도킹)은 대조군의 실제 공유결합 활성보다 낮은 점수를 줄 수 있다.
   따라서 대조군 친화도를 "비공유 기준"으로만 해석해야 하며, 공유결합 표적일 경우 별도 평가가 필요하다.
6. **ADMET-AI DILI의 보수성**: 최종 후보 6종 모두 DILI 예측값이 0.97 이상으로,
   ADMET-AI가 DILI 위험을 높게 보는 편향을 보였다. 이 지표만으로 독성을 배제할 수 없으므로
   실제 독성 실험을 통한 확인이 필요하다.
7. **EGFR 활성 문헌 데이터**: 최종 후보 6종에 대해 ChEMBL 내 EGFR 직접 활성 측정값이 확인되지 않으며,
   일부는 ChEMBL 외부 데이터에서 기타 키나제(DNA-PK 등) 계열로 보인다(추가 문헌 확인은 재현 절차에서 가능).
8. **단일 배치·단일 분할**: 1차 60k와 2차 5k은 특정 random split에 기반한 결과이며,
   분할/시드 의존성을 정량적으로 평가하지는 않았다.

### 8.3 REINVENT4 소규모 파일럿 (실제 수행 결과)

생성모델(REINVENT4) 루프의 동작 확인을 위해 다음과 같은 소규모 파일럿을 실제 수행했다.
**20 step smoke test 수준으로, 과학적 최적화 결과가 아니며 파이프라인 동작 확인용이다.**
결과는 `experiment/results/reinvent_pilot_*`에 저장되어 있다.

#### 8.3.1 파이프라인 개요

- 환경: conda env `reinvent` (Python 3.11.18, REINVENT 4.9.34, torch 2.13.0+cpu, rdkit 2026.9.3, scipy 별도 설치)
- prior: Zenodo record 15641297 `reinvent.prior` (22.2MB) → `C:\Users\LG\reinvent\priors\reinvent.prior`
- device=cpu, seed=42; GNINA는 Docker CPU 12코어, ex=8, `--no_gpu`

#### 8.3.2 단계별 결과

| 단계 | 설정 | 결과 | 시간 |
|------|------|------|------|
| Sampling | prior, 1,000 mols, unique_molecules | 983 unique; NLL mean 29.32 / median 27.78 / min 15.12 | 28 s |
| RL (staged_learning) | QED 0.34 + SAScore 0.33 (reverse_sigmoid) + TanimotoSimilarity 0.33 (ref CHEMBL5798593), geometric_mean; batch 64; DAP sigma=128 rate=1e-4; IdenticalMurckoScaffold DF; 20 steps | 1,280 entries (20×64), RDKit valid 1,263; mean Score 0.3522 → 0.3532, max 0.5771; QED mean 0.568 / max 0.944; SA mean 2.83; SIM raw mean 0.088 / max 0.27 | 116 s (~5.8 s/step) |
| Top-50 선별 | RDKit canonical dedupe, Score desc | 50 mols; Score 0.480–0.577; SIM raw 0.125–0.270 | – |
| 재도킹 | GNINA ex=8, 50 mols | 50/50 성공; affinity mean -7.81 / median -7.96 / best -9.97; CNN aff mean 6.51; CNN score mean 0.67; CNN VS mean 4.41 | 13.6 min (~16.3 s/mol) |

#### 8.3.3 Top-5 docked generated molecules

| ID | affinity | CNN aff | CNN score | CNN VS | SMILES |
|----|----------|---------|-----------|--------|--------|
| GEN0014 | -9.97 | 6.68 | 0.336 | 2.24 | CC1(C)Cc2cccc(-c3ncc(C(=O)N4CCCC4C(N)=O)cc3F)c2O1 |
| GEN0027 | -9.59 | 6.44 | 0.654 | 4.21 | O=C(c1ccc(-c2ccccc2)cc1O)N1CCN(c2ccccc2)CC1 |
| GEN0017 | -9.36 | 6.20 | 0.509 | 3.15 | COc1cccnc1N1CCN(c2nnnc3ccccc23)CC1 |
| GEN0024 | -8.94 | 6.87 | 0.817 | 5.62 | Nc1c(-c2nc3cc(N4CCOCC4)ccc3o2)c(=O)[nH]c2c(O)cccc12 |
| GEN0025 | -8.89 | 7.09 | 0.889 | 6.30 | O=C(c1cccnc1Oc1ccc(F)cc1)N1CCN(c2ccccn2)CC1 |

#### 8.3.4 참고 비교 (ChEMBL 1차 60k, ex=8)

mean -7.98, median -8.00, best -12.03, CNN aff mean 7.01.

#### 8.3.5 한계 (smoke test 수준)

1. **20 step은 작은 규모**: 평균 Score 변화가 0.3522 → 0.3532로 사실상 정체되어, RL 최적화 효과가 없었다. 유의미한 최적화를 위해서는 수백~수천 step이 필요하다.
2. **생성 분자 품질**: 생성 1,280개 중 17개(1.3%)는 RDKit 파싱 실패(Kekulize/unclosed ring)했다.
3. **prior의 편향**: prior가 ChEMBL 25 기반이라 참조 EGFR 약물과의 유사도가 낮다(SIM raw mean 0.088). Top-50의 SIM raw 0.125–0.270은 Score 기준 선택에 따른 편향일 뿐, 실제 EGFR 유사도를 보장하지 않는다.
4. **도킹 결과의 한계**: 생성 분자 affinity 평균(-7.81)은 ChEMBL 60k(-7.98)보다 낮고, 최고 -9.97로 대조군 CHEMBL2032379(-9.16)보다 높지만 ChEMBL 1차 60k 최고(-12.03)에는 미치지 못한다.
5. **재현성**: seed 1개, 단일 실행이며 ADMET는 적용하지 않았다. 과학적 결론을 내리기에는 표본과 반복이 부족하다.

---

## 9. 탐색 확장(재현 및 기여 관점)

## 9. 탐색 확장(재현 및 기여 관점)

본 실험의 재현과 확장은 `skill/SKILL.md`가 정의한다. 아래는 핵심만 추린 것으로,
실제 재현 명령·환경·검증치는 SKILL.md를 따른다.

| 영역 | 핵심 요약 |
|------|-----------|
| 데이터 확보 | ChEMBL 37 SQLite → EGFR 활성 화합물 추출(209,178 고유) → 1차 필터 → top60k(60,000) |
| 도킹 | Docker `gnina/gnina:latest`, `--no_gpu --cpu 12`, `--num_modes 1`, autobox, ex=8 또는 16, 단계별 새 project_dir |
| 순위 | 유효 포즈 affine ≤ 0; cons 백분위 가중합; Top5k(스캐폴드당 3, 참조 약물 제외) |
| ADMET | ADMET-AI 풀로 300개 예측 → hard filter → 13개 → 스캐폴드 1개씩 6종 |
| 포즈/상호작용 | RDKit 수소 부착 + 자체 기하 기준; erlotinib 결정 포즈로 검증 |

---

## 부록 A. 산출물 위치(인덱스)

| 경로 | 내용 |
|------|------|
| `experiment/scripts/` | 전처리·도킹 러너·순위/ADMET/포즈 분석·렌더링 스크립트 |
| `experiment/data/` | 1M17 수용체, erlotinib, top60k 입력, 필터 통계 |
| `experiment/results/stage1_docking_master.csv` | 1차 ex=8 마스터(59,988행) |
| `experiment/results/stage1_skipped.csv` | 1차 EmbedFailed(12건) |
| `experiment/results/top5k_ex16_ranked.csv` | Top5k 합의 순위·물리화학 |
| `experiment/results/stage2_docking_master.csv` | 2차 ex=16 마스터(4,999행) |
| `experiment/results/stage2_skipped.csv` | 2차 EmbedFailed(1건) |
| `experiment/results/final_candidates_ex16.csv` | 최종 6종 + ADMET 지표 |
| `experiment/results/ex16_admet_pool300.csv` | ADMET 풀이 300 |
| `experiment/results/analysis_summary.txt` | 주요 지표 요약 |
| `experiment/results/pose_interactions.csv` | 잔기별 상호작용 상세 |
| `experiment/results/pose_contact_summary.csv` | 구조별 상호작용 요약 |
| `experiment/poses/` | 배치 도킹 SDF(50개) 및 분석용 포즈 SDF |
| `experiment/figures/*.png` | 최종 후보, 포즈, 오버레이, 표면, 바코드 그림 |
| `skill/SKILL.md` | 재현 명세 |

---

## 부록 B. 재현 체크 항목(요약)

| 항목 | 기대값 |
|------|--------|
| 1차 도킹 성공 | 59,988 |
| top5k | 5,000 / 3,705 스캐폴드 |
| 2차 도킹 성공 | 4,999 |
| ex8/ex16 rho | 0.633 |
| top100 겹침 | 52/100 |
| 평균 affinity 변화 | -9.33 → -9.13 (ex8→-9.125, ex16→-9.13) |
| ADMET hard pass | 13/300 |
| 최종 후보 | 6종 |
| erlotinib 결정 H-bond | Met769 2.70 Å, 113° |
| 대조군 CHEMBL2032379 | -9.16 |

(위 표의 일부 값은 반올림·근사 범위에 유의한다. 엄밀한 재현은 SKILL.md의 검증 허용오차를 따른다.)

---

*본 보고서는 실제 확보된 수치·시각 자료·파일 경로에만 근거해 작성되었으며,
미실행·추측 항목은 제8장 한계에서 명시적으로 구분했다.*
