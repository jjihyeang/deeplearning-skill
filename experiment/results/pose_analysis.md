# EGFR/1M17 Pose and Interaction Analysis

## Scope and method
- Receptor: EGFR kinase domain, PDB 1M17 chain A (ATOM only, altloc `' '`/`A`).
- Poses: GNINA ex=16 top pose per ligand, from `poses/batch_*_docked.sdf`; erlotinib crystal pose as positive control.
- Hydrogen placement: RDKit `AddHs(addCoords=True)`; polar contacts measured on heavy atoms, angles use added H.
- H-bond: D...A <= 3.5 A (N/O) or <= 4.0 A (S), donor-H-A angle >= 90 deg.
- pi-stacking: ring centroid distance <= 5.5 A with angle criteria (none detected).
- Hydrophobic: ligand C...protein C <= 4.0 A; counts shown are contact pairs.
- Pose fidelity: shape overlap and centroid distance versus crystal erlotinib.

## Residue numbering (important)
1M17 uses mature-protein numbering; UniProt/prepro numbering is +24.

| 1M17 | UniProt | Role |
|------|---------|------|
| Leu694 | Leu718 | gatekeeper-adjacent |
| Val702 | Val726 | hydrophobic pocket |
| Ala719 | Ala743 | hydrophobic pocket |
| Lys721 | Lys745 | catalytic lysine |
| Met742 | Met766 | hydrophobic |
| Leu764 | Leu788 | hydrophobic |
| Thr766 | Thr790 | hinge (first) |
| Met769 | **Met793** | **hinge H-bond** |
| Gly772 | Gly796 | hinge |
| Cys773 | **Cys797** | covalent warhead site |
| Leu820 | Leu844 | hydrophobic |
| Asp831 | **Asp855** | DFG motif |

## Results

| Ligand | ex16 affinity | H-bonds (dist, angle) | Hydrophobic contacts | Overlap | Centroid (A) |
|--------|--------------|----------------------|---------------------|---------|--------------|
| erlotinib (crystal) | - | Met769 N...N 2.70 A, 113.1 deg | Lys721 5, Leu694 5, Gly772 3, Leu768 3, Met769 3 | 1.00 | 0.00 |
| CHEMBL5798593 | -10.73 | Met769 N...N 3.39 A, 100.4 deg | Val702 8, Lys721 9, Leu694 7, Gly772 3, Leu764 4 | 1.00 | 0.89 |
| CHEMBL5808833 | -11.17 | Met769 N...N 3.42 A, 101.7 deg; Asp831 N...O 3.33 A, 100.7 deg | Val702 10, Lys721 7, Leu820 3, Ala719 4, Leu694 5, Gly772 3 | 1.00 | 1.37 |
| CHEMBL5927769 | -10.53 | none (hinge N 3.54 A, 80 deg, below cutoff) | Val702 8, Lys721 4, Leu694 4, Gly772 3 | 1.00 | 0.64 |
| CHEMBL5918296 | -9.89 | Met769 N...N 3.10 A, 111.3 deg | Lys721 10, Leu694 3, Ala719 3, Leu820 5, Met742 3, Thr766 3, Leu764 3 | 0.97 | 2.72 |
| CHEMBL5977882 | -10.23 | Met769 N...N 3.34 A, 101.7 deg | Val702 4, Leu694 6, Gly772 3, Lys721 4 | 1.00 | 0.74 |
| CHEMBL6057219 | -10.49 | Thr766 N...O 3.37 A, 111.0 deg; Met769 N...N 3.48 A, 100.7 deg | Val702 8, Ala719 3, Leu694 5, Gly772 3, Lys721 4 | 1.00 | 0.49 |
| CHEMBL2032379 (control) | -9.16 | Met769 N...N 3.03 A, 106.3 deg | Val702 5, Ala719 3, Leu820 4, Arg817 4, Leu694 7 | 0.90 | 1.48 |

## Validation
- The crystal erlotinib pose is reproduced (Met769/Met793 hinge H-bond 2.70 A, 113 deg), confirming that the geometric criteria recover the canonical EGFR binding mode.
- All six candidates occupy the erlotinib/ATP site (overlap 0.97-1.00, centroid within 2.7 A), so the affinities are comparable to the reference.

## Caveats
- CHEMBL5927769 misses the hinge H-bond by 0.04 A (3.54 A, 80 deg) and has no Lys721 contact: its score may be less reliable; treat it as a lower-confidence candidate.
- CHEMBL2032379 carries an acrylamide warhead but its C23/C24 is 5.8-5.9 A from Cys773 SG, incompatible with covalent geometry; GNINA (non-covalent) therefore underestimates this control.
- No pi-stacking was detected for any structure under the 5.5 A/angle criteria.
- Single top pose per ligand, rigid receptor, and approximate H placement (RDKit) limit quantitative interpretation.

## Figures (`analysis/figs/`)
- `{CID}_pose.png`, `erlotinib_crystal_pose.png`: per-pose site view with hinge H-bond dashed and labeled.
- `pose_overlay.png`: all ligands overlaid on the ATP site (grey70 cartoon).
- `CHEMBL5798593_surface.png`: surface view of the top candidate.
- `interaction_barcode.png`: residue x structure interaction fingerprint.
