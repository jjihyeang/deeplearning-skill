# REINVENT4 소규모 파일럿 요약 (2026-12-15)

## 목적
생성모델(REINVENT4) 루프(prior sampling -> RL -> GNINA 재도킹)가 현재 CPU
환경에서 동작하는지 확인. **20 step smoke test이며 과학적 최적화 결과가 아님.**

## 환경
- REINVENT 4.9.34 (conda env `reinvent`, Python 3.11.18, torch 2.13.0+cpu,
  rdkit 2026.9.3, scipy 별도 설치)
- prior: Zenodo record 15641297 `reinvent.prior` (22.2MB) ->
  `C:\Users\LG\reinvent\priors\reinvent.prior`
- device=cpu, seed=42; GNINA는 Docker CPU 12코어, ex=8, `--no_gpu`

## 단계별 결과

| 단계 | 설정 | 결과 | 시간 |
|------|------|------|------|
| Sampling | prior, 1,000 mols, unique | 983 unique; NLL mean 29.32 / median 27.78 / min 15.12 | 28 s |
| RL (staged_learning) | QED 0.34 + SAScore 0.33 (reverse_sigmoid) + TanimotoSimilarity 0.33 (ref CHEMBL5798593), geometric_mean; batch 64; DAP sigma=128 rate=1e-4; IdenticalMurckoScaffold DF; 20 steps | 1,280 entries (20x64), RDKit valid 1,263; mean Score 0.3522 -> 0.3532, max 0.5771; QED mean 0.568 / max 0.944; SA mean 2.83; SIM raw mean 0.088 / max 0.27 | 116 s (~5.8 s/step) |
| Top-50 선별 | RDKit canonical dedupe, Score desc | 50 mols; Score 0.480-0.577; SIM raw 0.125-0.270 | - |
| 재도킹 | GNINA ex=8, 50 mols | 50/50 성공; affinity mean -7.81 / median -7.96 / range -9.97~-5.66; CNN aff mean 6.51; CNN score mean 0.67; CNN VS mean 4.41 | 13.6 min (~16.3 s/mol) |

## 참고 비교 (ChEMBL 1차 60k, ex=8)
mean -7.98, median -8.00, best -12.03, CNN aff mean 7.01.

## Top-5 docked generated molecules

| ID | affinity | CNN aff | CNN score | CNN VS | SMILES |
|----|----------|---------|-----------|--------|--------|
| GEN0014 | -9.97 | 6.68 | 0.336 | 2.24 | CC1(C)Cc2cccc(-c3ncc(C(=O)N4CCCC4C(N)=O)cc3F)c2O1 |
| GEN0027 | -9.59 | 6.44 | 0.654 | 4.21 | O=C(c1ccc(-c2ccccc2)cc1O)N1CCN(c2ccccc2)CC1 |
| GEN0017 | -9.36 | 6.20 | 0.509 | 3.15 | COc1cccnc1N1CCN(c2nnnc3ccccc23)CC1 |
| GEN0024 | -8.94 | 6.87 | 0.817 | 5.62 | Nc1c(-c2nc3cc(N4CCOCC4)ccc3o2)c(=O)[nH]c2c(O)cccc12 |
| GEN0025 | -8.89 | 7.09 | 0.889 | 6.30 | O=C(c1cccnc1Oc1ccc(F)cc1)N1CCN(c2ccccn2)CC1 |

## 산출 파일 (results/)
- `reinvent_pilot_sampling.csv`: sampling 출력 (SMILES, SMILES_state, NLL)
- `reinvent_pilot_rl_sl_1.csv`: RL 전 step 생성 분자별 Agent/Prior/Target/Score/QED/SA/SIM/step
- `reinvent_pilot_gen_top50_ranked.csv`: 재도킹 대상 top-50 (Score, QED, SA, SIM, SMILES, step)
- `reinvent_pilot_docking_master.csv`: GNINA ex=8 재도킹 결과 50행
- 원본: `C:\Users\LG\reinvent\work\sampling\sampling.csv`,
  `C:\Users\LG\reinvent\work\rl\sl_1.csv`, `...\gen_top50_ranked.csv`,
  `C:\Users\LG\docking_project_egfr_gen\docking_master_results.csv`

## 한계
- 20 step은 하이퍼파라미터/파이프라인 동작 확인용 smoke test. 평균 Score 변화
  0.3522 -> 0.3532로 사실상 정체되어 RL 최적화 효과 없음.
- 생성 1,280개 중 17개(1.3%)는 RDKit 파싱 실패(Kekulize/unclosed ring).
- prior가 ChEMBL 25 기반이라 참조 EGFR 약물과의 유사도가 낮음(SIM raw mean 0.088).
  Top-50의 SIM raw 0.125-0.270은 Score 기준 선택에 따른 편향일 뿐.
- 생성 분자 affinity 평균(-7.81)은 ChEMBL 60k(-7.98)보다 낮음. 유의미한 최적화에는
  수백~수천 step, transfer learning, 물성/도킹 스코어 통합이 필요.
- seed 1개, 단일 실행, ADMET 미적용.
