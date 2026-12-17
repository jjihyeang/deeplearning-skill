---
name: egfr-virtual-screening
description: Reproduce a GNINA virtual screen of ChEMBL 37 against the EGFR kinase domain (PDB 1M17, erlotinib), with consensus ranking, ex=16 refinement, ADMET hard filtering, and pose interaction analysis. Use when rerunning, auditing, or extending this EGFR screen.
---

# EGFR Virtual Screening (ChEMBL 37 -> 1M17) Reproducibility Skill

이 문서만으로 동일한 실험을 처음부터 재현할 수 있도록 작성되었습니다.
모든 명령은 Windows PowerShell 기준입니다. 경로는 원본 머신 경로이므로,
다른 환경에서는 `ROOT`만 바꾸어 사용하십시오.

```
ROOT        = C:\Users\LG
PROJ1       = %ROOT%\docking_project_egfr            (1차 ex=8)
PROJ2       = %ROOT%\docking_project_egfr_ex16       (2차 ex=16)
SCRIPTS     = <repo>\experiment\scripts
DATA        = <repo>\experiment\data
RESULTS     = <repo>\experiment\results
```

## 0. 목표 산출물 (성공 판정)

- `results/stage1_docking_master.csv`: 59,988행 (99.98%, skipped 12)
- `results/top5k_ex16_ranked.csv` + `top5k_ex16.txt`: 5,000 / 3,705 스캐폴드
- `results/stage2_docking_master.csv`: 4,999행
- `results/final_candidates_ex16.csv`: 6행
- `results/pose_interactions.csv`, `pose_contact_summary.csv`
- `figures/*.png`: 포즈 8종 + 오버레이 + 표면 + 상호작용 barcode + 최종 후보 그리드

## 1. 환경

| 용도 | 구성 | 확인 |
|------|------|------|
| 도킹 | Docker Desktop(WSL2) + `gnina/gnina:latest` (약 62 GB), CPU 12코어 | `docker run --rm gnina/gnina gnina --version` |
| 도킹/전처리 Python | `C:\Users\LG\docking\env\python.exe` (Python 3.11, rdkit 2026.09.2, numpy, pandas, requests) | `-c "import rdkit"` |
| ADMET | `C:\Users\LG\miniforge3\envs\admet_ai\python.exe` (admet_ai 2.0.1, chemprop) | `-c "from admet_ai import ADMETModel"` |
| 렌더링 | `C:\Users\LG\miniforge3\envs\pymol\Scripts\pymol.exe` (conda-forge pymol-open-source, headless) | `pymol -cq -c "print(cmd.get_version())"` |
| 분석/그림 | `C:\Users\LG\prolif_env\Scripts\python.exe` (rdkit, matplotlib, numpy, pandas) | `-c "import matplotlib"` |

참고: GNINA는 GPU 없이 `--no_gpu --cpu 12`로 실행합니다(Windows Docker GPU
불안정 회피). 1차 60k는 약 7일, 2차 5k ex=16은 약 38시간 소요되었습니다.

### 환경 재생성 (요약)

```powershell
# 도킹 Python
conda create -n docking python=3.11 -y
conda run -n docking pip install rdkit numpy pandas requests

# ADMET
conda create -n admet_ai python=3.11 -y
conda run -n admet_ai pip install admet-ai==2.0.1 pandas

# PyMOL
conda create -n pymol -c conda-forge pymol-open-source -y

# 분석
conda create -n analysis python=3.11 -y
conda run -n analysis pip install rdkit matplotlib numpy pandas
```

## 2. 입력 데이터

### 2.1 ChEMBL 37 추출

ChEMBL 37 SQLite dump에서 EGFR(CHEMBL203) 활성 화합물의 `chembl_id, canonical_smiles`를
추출하여 `chembl_37_id_smiles.txt`(탭 구분, 헤더 포함)로 저장합니다. 중복 제거 후
유효 분자 209,178개가 기대값입니다.

```sql
WITH egfr AS (SELECT tid FROM target_dictionary WHERE chembl_id='CHEMBL203')
SELECT md.chembl_id, cs.canonical_smiles
FROM activities act
JOIN assays a             ON a.assay_id = act.assay_id
JOIN egfr                 ON egfr.tid   = a.tid
JOIN molecule_dictionary md ON md.molregno = act.molregno
JOIN compound_structures cs ON cs.molregno = act.molregno
WHERE act.standard_type IN ('IC50','Ki','Kd')
  AND act.standard_relation='='
  AND act.standard_value IS NOT NULL
  AND cs.canonical_smiles IS NOT NULL
GROUP BY md.chembl_id;
```

### 2.2 수용체와 상자

- `1M17.pdb` -> chain A, ATOM 레코드만 남긴 `receptor.pdb` (물/리간드 제거).
  Cys751에 altloc A/B가 있으므로 분석 단계에서 altloc `' '`/`'A'`만 사용합니다.
- 공결정 리간드 ERL(erlotinib)을 HETATM에서 추출해 `crystal_ligand.sdf` 생성.
- 도킹 상자: `--autobox_ligand crystal_ligand.sdf` (erlotinib 중심, 자동 크기).

### 2.3 번호 체계 경고

1M17는 성숙 단백질 번호를 사용합니다. UniProt/prepro와 +24 차이:
Met769=**Met793**(힌지), Lys721=Lys745, Thr766=Thr790, Cys773=**Cys797**,
Asp831=Asp855(DFG), Leu694=Leu718, Val702=Val726, Ala719=Ala743,
Leu764=Leu788, Gly772=Gly796, Leu820=Leu844, Thr830=Thr854, Met742=Met766.
보고서/해석에서는 두 번호를 병기합니다.

## 3. Step 1 - 물성/구조 필터

```powershell
& C:\Users\LG\docking\env\python.exe <SCRIPTS>\prefilter_egfr.py --workers 12 --target 90000 --cap 25
```

`prefilter_egfr.py` 내부의 `INPUT`(추출 txt), `OUT_DIR`, `FINAL_TXT` 경로를 환경에 맞게
수정합니다.

필터 기준:
- RDKit 파싱 성공, canonical SMILES 중복 제거
- 200 <= MW <= 600, -1 <= logP <= 5
- HBD <= 5, HBA <= 10, rotB <= 10, TPSA <= 140
- PAINS 제외
- 참조 EGFR 약물 6종(erlotinib, gefitinib, afatinib, osimertinib, lapatinib, dacomitinib)에
  대한 ECFP4 Tanimoto 유사도 >= 0.20
- 스캐폴드당 최대 25개(ACYCLIC은 500), 목표 90,000개, 유사도 내림차순

기대값(`egfr_filter_stats.txt`):
```
unique_candidates 202277
count_sim_ge_0.20 202277 / 0.25 33266 / 0.30 8412 / 0.35 3899 / 0.40 2343 / 0.45 1432
selected 90000   unique_scaffolds_selected 43194
filter_counts {'sim_lt_020':1669759,'mw':308097,'candidates':209178,'props':148003,'logp':456023,'pains':106323,'invalid':436}
```

## 4. Step 2 - 도킹 라이브러리 60k 선정

`egfr_candidates.csv`(202,277행, similarity 컬럼 포함)에서 유사도 내림차순 상위
60,000개를 `chembl_37_egfr_top60k.txt`로 저장합니다(탭: chembl_id, smiles, 헤더 포함).

```powershell
& C:\Users\LG\docking\env\python.exe -c "import pandas as pd; d=pd.read_csv(r'C:\Users\LG\docking_project\egfr_candidates.csv'); d.sort_values('similarity',ascending=False).head(60000)[['chembl_id','smiles']].to_csv(r'C:\Users\LG\docking_project_egfr\chembl_37_egfr_top60k.txt',sep='\t',index=False)"
```

검증: 60,001줄(헤더 포함), 첫 행은 CHEMBL553(erlotinib).

## 5. Step 3 - 1차 도킹 (ex=8)

```powershell
cd C:\Users\LG\docking_project
& C:\Users\LG\docking\env\python.exe run_overnight_docking.py `
  --deadline "2026-12-16 23:59:59" --exhaustiveness 8 --chunk_size 50 --slice_lines 100 `
  --input_file C:\Users\LG\docking_project_egfr\chembl_37_egfr_top60k.txt `
  --project_dir C:\Users\LG\docking_project_egfr
```

특징:
- 50분자씩 SDF 배치 -> Docker GNINA(`--autobox_ligand crystal_ligand.sdf --num_modes 1
  --exhaustiveness 8 --cpu 12 --no_gpu`) -> 결과를 `poses/batch_*_docked.sdf`와
  `docking_master_results.csv`에 누적.
- `state.json` 기반 재개. **단계마다 새 `--project_dir`를 사용**해야 꼬이지 않습니다.
- 장시간 실행은 `Start-Process ... -RedirectStandardOutput/-RedirectStandardError`로
  백그라운드 실행(도구가 `ChildProcess.kill` 오류를 내도 프로세스는 정상 기동).

기대값: 59,988/60,000 성공, `docking_skipped.csv` 12건(EmbedFailed), 평균 ex=8
affinity 약 -8.5 ~ -9 kcal/mol 범위, 상위 -12 부근.

## 6. Step 4 - 합의 순위와 Top5k 선정

```powershell
& C:\Users\LG\docking\env\python.exe <SCRIPTS>\make_top5k.py
```

- 유효 포즈: `affinity_kcal_mol <= 0`
- 백분위(높을수록 좋음) 혼합:
  `cons = 0.40*pct(affinity) + 0.35*pct(cnn_affinity) + 0.15*pct(cnn_vs) + 0.10*pct(cnn_score)`
- 참조 약물 SMILES 및 알려진 EGFR 약물 6종
  (CHEMBL553/939/3353410/554/1173655/2110732) 제외
- 스캐폴드당 최대 3개, 상위 5,000개

기대값: 3,705 스캐폴드, affinity -8.18 ~ -12.03 kcal/mol, 5,000행.

## 7. Step 5 - 정밀 재도킹 (ex=16)

```powershell
cd C:\Users\LG\docking_project
& C:\Users\LG\docking\env\python.exe run_overnight_docking.py `
  --deadline "2026-12-16 23:59:59" --exhaustiveness 16 --chunk_size 50 --slice_lines 100 `
  --input_file C:\Users\LG\docking_project_egfr_ex16\top5k_ex16.txt `
  --project_dir C:\Users\LG\docking_project_egfr_ex16
```

선행: `PROJ2`에 `receptor.pdb`, `crystal_ligand.sdf`, `top5k_ex16.txt` 복사.
기대값: 4,999/5,000(1 EmbedFailed), 평균 분자당 약 27-28초(12 CPU), 총 약 38시간.
재현성: ex8 vs ex16 Spearman 0.633, top100 겹침 52/100, 평균 -9.33 -> -9.13.

## 8. Step 6 - ADMET와 최종 후보

```powershell
& C:\Users\LG\miniforge3\envs\admet_ai\python.exe <SCRIPTS>\final_analysis.py
```

- 풀: cons 내림차순, 스캐폴드당 2개, affinity>0 제외, 최대 300개
- ADMET-AI 예측: hERG, DILI, AMES, ClinTox, HIA_Hou, Solubility_AqSolDB, QED, BBB, CYP3A4
- hard filter:
  `hERG<=0.60 & AMES<=0.40 & ClinTox<=0.50 & HIA_Hou>=0.90 & Solubility_AqSolDB>=-5.5 & QED>=0.30`
- 통과 13개 중 cons 상위, 스캐폴드 1개씩 최종 6개

기대 최종 6종: CHEMBL5798593, CHEMBL5808833, CHEMBL5927769, CHEMBL5918296,
CHEMBL5977882, CHEMBL6057219. (DILI는 전부 >0.97로 보수적 -> 한계로 명시.)

## 9. Step 7 - 포즈 추출, 상호작용, 그림

```powershell
# 9.1 포즈/복합체 추출 (배치 SDF -> 개별 SDF + receptor+ligand PDB)
& C:\Users\LG\docking\env\python.exe <SCRIPTS>\extract_poses.py

# 9.2 커스텀 기하 상호작용 분석 (H-bond/소수성/pi 기준)
& C:\Users\LG\prolif_env\Scripts\python.exe <SCRIPTS>\interactions.py

# 9.3 PyMOL 렌더 (포즈 8종, 오버레이, 표면)
& C:\Users\LG\prolif_env\Scripts\python.exe <SCRIPTS>\make_pose_figs.py

# 9.4 상호작용 barcode
& C:\Users\LG\prolif_env\Scripts\python.exe <SCRIPTS>\barcode.py
```

분석 기준:
- H-bond: D...A <= 3.5 A (N/O), <= 4.0 A (S), donor-H-A >= 90 deg
- pi-stacking: ring centroid <= 5.5 A + 각도 조건 (본 실험에서는 검출 0)
- 소수성: 리간드 C...단백질 C <= 4.0 A

검증용 기대값:
- erlotinib 결정 포즈: Met769 N...N 2.70 A, 113.1 deg (힌지 H-bond 재현)
- 후보 6종 중 5종 Met769 H-bond + erlotinib 사이트 overlap >= 0.97
- CHEMBL5927769는 H-bond 0 (3.54 A/80 deg, cutoff 미달) -> 저신뢰 플래그
- 대조군 CHEMBL2032379: -9.16, Met769 3.03 A

주의(재현 함정):
- PyMOL PML은 **BOM 없는 UTF-8**로 저장(Windows `Set-Content -Encoding utf8`은 BOM 추가
  -> 첫 `load` SyntaxError). `[IO.File]::WriteAllText($p,$t,(New-Object Text.UTF8Encoding($false)))`.
- PyMOL 색상: `grey85`는 미정의(검게 렌더). `grey70` 사용 + `set ray_opaque_background, 1`.
- SDF에 수소가 거의 없음 -> RDKit `AddHs(addCoords=True)`로 부착 후 기하 계산.
- matplotlib 특수문자(–, π, ∝, →)는 glyph 누락 위험 -> ASCII로 대체.
- 1M17 altloc: Cys751 A/B 중복 제거(altloc `' '`/`'A'`만).

## 9b. (선택) REINVENT4 생성 파일럿 - 20 step smoke test

목적: prior sampling -> RL -> GNINA 재도킹 루프가 CPU 환경에서 도는지 확인.
**20 step은 파이프라인 동작 확인용이며 과학적 최적화 결과가 아닙니다.**

```powershell
# 1) 환경/prior
conda create -n reinvent python=3.11 -y
conda run -n reinvent pip install git+https://github.com/MolecularAI/REINVENT4.git scipy
# Zenodo record 15641297의 reinvent.prior(22.2MB) -> C:\Users\LG\reinvent\priors\reinvent.prior
# 참고: config 예시는 https://github.com/MolecularAI/REINVENT4 (configs/)

# 2) prior sampling (device=cpu, model_file=reinvent.prior, num_smiles=1000, unique_molecules=true)
#    reinvent -d cpu -s 42 -l sampling.log sampling.toml   (cwd = toml이 있는 폴더)

# 3) RL(staged_learning): QED 0.34 + SAScore 0.33(reverse_sigmoid low=1 high=10 k=0.5)
#    + TanimotoSimilarity 0.33(radius=2, ref=CHEMBL5798593 SMILES), geometric_mean,
#    batch 64, DAP sigma=128 rate=1e-4, IdenticalMurckoScaffold DF,
#    stage: min_steps=5 max_steps=20 max_score=0.9, chkpt_file=stage1.chkpt
#    reinvent -d cpu -s 42 -l rl.log rl.toml

# 4) sl_1.csv에서 RDKit canonical 중복 제거, Score 내림차순 상위 50 -> gen_top50.txt

# 5) run_overnight_docking.py --exhaustiveness 8 --chunk_size 50 --slice_lines 100
#    --input_file ...\gen_top50.txt --project_dir ...\docking_project_egfr_gen
```

기대값(CPU 12코어, seed 42): sampling 983 unique / 28 s (NLL mean 29.32);
RL 1,280 entries(20x64), RDKit valid 1,263, 116 s(~5.8 s/step), 평균 Score
0.3522 -> 0.3532, max 0.5771; top-50 도킹 50/50 / 13.6 min(~16.3 s/mol),
affinity mean -7.81 / median -7.96 / best -9.97 (ChEMBL 1차 세트 -7.98 / -12.03).

한계: 20 step smoke test로 score 개선이 사실상 없음(0.3522 -> 0.3532).
생성 1,280개 중 17개(1.3%)는 RDKit 파싱 실패. prior는 ChEMBL 25 기반이라
참조 약물과의 유사도가 낮고(SIM raw mean 0.088), 유의미한 최적화에는
수백~수천 step, transfer learning, 도킹/물성 스코어 통합이 필요합니다.
결과 요약/CSV: `experiment/results/reinvent_pilot_*`.

## 10. 재현 검증 체크리스트

| 항목 | 기대값 | 허용 오차 |
|------|--------|-----------|
| 1차 도킹 성공 | 59,988 | +-10 |
| top5k 수 | 5,000 / 3,705 스캐폴드 | +-5 |
| 2차 도킹 성공 | 4,999 | +-5 |
| ex8-ex16 Spearman | 0.633 | +-0.03 |
| top100 겹침 | 52 | +-5 |
| 평균 affinity 변화 | -9.33 -> -9.13 | +-0.1 |
| ADMET hard pass | 13/300 | +-2 |
| 최종 후보 수 | 6 | 같음 |
| erlotinib 힌지 H-bond | 2.70 A / 113 deg | +-0.1 A |
| 대조군 CHEMBL2032379 | -9.16 | +-0.2 |

## 11. 알려진 실패 모드

- **GNINA Docker GPU 크래시**: `--no_gpu`로 CPU 실행. 드라이버/CUDA 조합 문제 회피.
- **state.json 충돌**: 새 단계는 반드시 새 `--project_dir`.
- **Prolif 사용 불가**: 1M17+GNINA SDF 조합에서 `FragmentedResidueError`/원자 수 불일치
  -> 본 스킬은 커스텀 기하 분석을 사용(의존성 없음).
- **EmbedFailed**: GNINA가 분자 임베딩 실패 -> `docking_skipped.csv` 기록 후 계속.
- **ADMET-AI 콘솔 인코딩**: `PYTHONUTF8=1`, `PYTHONIOENCODING=utf-8` 설정.
- **한글 경로/콘솔 mojibake**: 결과는 UTF-8 파일로 저장하고 UTF-8로 읽기.

## 12. 산출물 위치

- 스크립트: `experiment/scripts/`
- 입력/수용체: `experiment/data/`
- 결과 CSV: `experiment/results/`
- 포즈 SDF: `experiment/poses/`
- 그림: `experiment/figures/`
- 보고서: `report/`

## 13. 보고서 재현 규칙 (제출용)

보고서는 다음 규칙으로 작성한 뒤 PDF로 변환하여 제출한다.

- 폰트: 본문 `font-size: 11pt` 고정(`report/_make_pdf.py`의 `body` CSS를 `11pt`로 수정).
- 분량: A4 PDF 총 20쪽 이내.
- 서술: 표·그림 중심, 텍스트는 함축 서술. 수치·표는 실제 실행 결과로만 기재하며 근거는 `experiment/results/` CSV로 뒷받침.
- 그림: 보고서 본문에 그림 12장 삽입(PDB 구조·리간드·포즈·overlay·표면·상호작용 barcode·최종 후보 그리드 등).
- 모델명 명시: 보고서 개요 및 기술 부분에 사용 모델명을 `Solar Pro 4`로 명시.
- 모델·추론 설정(권장): `Solar Pro 4` 또는 `Solar Mini 4.5`로 보고서를 생성·재현할 때 **reasoning level은 `max`, context 크기는 모델이 허용하는 최대치**로 지정한다. 이 스킬은 13개 장의 실행 명세와 `experiment/results/` CSV·포즈 그림·상호작용 표를 한꺼번에 근거로 삼아야 하므로, 설정이 낮으면 단계·수치가 누락된 보고서가 나온다. 보고서 재현·검증은 같은 설정(reasoning `max`·최대 context)에서 이루어지므로, 보고서 메타데이터의 모델명 옆에 실제 사용한 reasoning·context 설정을 함께 적어 두는 것을 권장한다(확인되지 않은 설정값은 적지 않는다).
- 타겟 선정 이유: §1 개요에 **왜 이 표적을 골랐는지**를 (a) 질환 연관성, (b) 표적·구조 근거, (c) 데이터 가용성 순으로 명시한다. 예: EGFR — 비소세포폐암(NSCLC) 등 항암 표적, `PDB 1M17`(erlotinib 공결정)로 ATP 결합 포켓이 규명된 구조, ChEMBL 37에서 EGFR 활성 화합물 209,178개 확보. "수업자료에서 가져왔다"처럼 조사·판단 과정이 드러나지 않는 서술은 쓰지 않는다.
- 변환: `report/_make_pdf.py`(markdown → playwright chromium PDF). 실행 전 `playwright install chromium` 필요. weasyprint는 cairo DLL 누락으로 사용 불가.
- 제출 패키지: `report/AI딥러닝기초_EGFR_가상스크리닝_보고서_20251287_안지혜.pdf`를 저장소에 커밋 포함.

검증: PDF 페이지 수 ≤ 20, 5쪽 그림 렌더링 정상.
