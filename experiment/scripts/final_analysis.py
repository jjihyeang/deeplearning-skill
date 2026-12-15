import csv, os, json, math
import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import Draw, Descriptors
from admet_ai import ADMETModel

PROJ = r"C:\Users\LG\docking_project_egfr_ex16"
MASTER = os.path.join(PROJ, "docking_master_results.csv")
MAP = os.path.join(PROJ, "top5k_ex16_ranked.csv")

mp = {r["chembl_id"]: r for r in csv.DictReader(open(MAP, encoding="utf-8"))}
rows = []
for r in csv.DictReader(open(MASTER, encoding="utf-8")):
    try:
        a = float(r["affinity_kcal_mol"]); ca = float(r["cnn_affinity"])
        cs = float(r["cnn_score"]); cv = float(r["cnn_vs"])
    except Exception:
        continue
    if a > 0 or ca <= 0: continue
    m = mp.get(r["chembl_id"], {})
    r.update(a=a, ca=ca, cs=cs, cv=cv, m=m)
    rows.append(r)
print("ex16 rows", len(rows), flush=True)

def pct(vals, hb):
    n=len(vals); order=sorted(range(n), key=lambda i: vals[i], reverse=hb)
    out=[0.0]*n
    for k,i in enumerate(order): out[i]=1.0-k/(n-1)
    return out

ra=pct([r["a"] for r in rows], False); rc=pct([r["ca"] for r in rows], True)
rv=pct([r["cv"] for r in rows], True); rs=pct([r["cs"] for r in rows], True)
for i,r in enumerate(rows):
    r["cons"]=0.40*ra[i]+0.35*rc[i]+0.15*rv[i]+0.10*rs[i]

# ex8 vs ex16 comparison
ex8 = np.array([float(r["m"].get("affinity", "nan")) for r in rows])
ex16 = np.array([r["a"] for r in rows])
mask = ~np.isnan(ex8)
def spearman(x, y):
    rx = pd.Series(x).rank().values; ry = pd.Series(y).rank().values
    return np.corrcoef(rx, ry)[0,1]
rho = spearman(ex8[mask], ex16[mask])
k8 = set(sorted([r for r in rows if not math.isnan(float(r["m"].get("affinity")))] , key=lambda r: float(r["m"]["affinity"]))[:100][i]["chembl_id"] for i in range(100))
k16 = set(r["chembl_id"] for r in sorted(rows, key=lambda r: r["a"])[:100])
overlap = len(k8 & k16)
print("spearman ex8/ex16", round(rho,3), "top100 overlap", overlap, flush=True)
print("mean aff ex8", round(float(np.nanmean(ex8)),3), "ex16", round(float(np.mean(ex16)),3), flush=True)
print("mean cnn ex16", round(float(np.mean([r['ca'] for r in rows])),3), flush=True)

# pool: top 300 by consensus, max 2 per scaffold
rows_sorted = sorted(rows, key=lambda r: -r["cons"])
pool=[]; per={}
for r in rows_sorted:
    sc = r["m"].get("scaffold","NA")
    if per.get(sc,0) >= 2: continue
    per[sc]=per.get(sc,0)+1
    pool.append(r)
    if len(pool) >= 300: break
print("pool", len(pool), flush=True)

model = ADMETModel()
pred = model.predict(smiles=[r["smiles"] for r in pool]).reset_index(drop=True)

df = pd.DataFrame({
 "chembl_id":[r["chembl_id"] for r in pool],
 "smiles":[r["smiles"] for r in pool],
 "aff16":[r["a"] for r in pool],
 "cnn_score":[r["cs"] for r in pool],
 "cnn_aff":[r["ca"] for r in pool],
 "cnn_vs":[r["cv"] for r in pool],
 "cons_pct":[round(r["cons"]*100,2) for r in pool],
 "aff8":[float(r["m"].get("affinity", "nan")) for r in pool],
 "sim":[float(r["m"].get("similarity", "nan")) for r in pool],
 "mw":[float(r["m"].get("mw", "nan")) for r in pool],
 "logp":[float(r["m"].get("logp", "nan")) for r in pool],
 "tpsa":[float(r["m"].get("tpsa", "nan")) for r in pool],
 "scaffold":[r["m"].get("scaffold","") for r in pool],
})
for c in pred.columns: df[c] = pred[c].values
df["LE"] = [-a / Chem.MolFromSmiles(s).GetNumHeavyAtoms() for a, s in zip(df["aff16"], df["smiles"])]
df.to_csv(os.path.join(PROJ, "ex16_admet_pool300.csv"), index=False)

hard = (df["hERG"]<=0.6)&(df["AMES"]<=0.4)&(df["ClinTox"]<=0.5)&(df["HIA_Hou"]>=0.9)&(df["Solubility_AqSolDB"]>=-5.5)&(df["QED"]>=0.30)
print("hard_pass", int(hard.sum()), flush=True)
f = df[hard].copy().sort_values(["cons_pct","aff16"], ascending=[False, True])

fin=[]; seen=set()
for _,r in f.iterrows():
    if r["scaffold"] in seen: continue
    seen.add(r["scaffold"]); fin.append(r)
    if len(fin)>=6: break
fin = pd.DataFrame(fin)
cols = ["chembl_id","aff16","aff8","cnn_aff","cnn_score","cnn_vs","cons_pct","LE","QED","hERG","DILI","AMES","ClinTox","Solubility_AqSolDB","HIA_Hou","BBB_Martins","CYP3A4_Veith","mw","logp","tpsa","sim","scaffold"]
fin[cols].to_csv(os.path.join(PROJ, "final_candidates_ex16.csv"), index=False)
print(fin[cols].to_string(index=False), flush=True)

# 2D structures
mols=[]; legends=[]
for _,r in fin.iterrows():
    m=Chem.MolFromSmiles(r["smiles"])
    mols.append(m)
    legends.append(f"{r['chembl_id']}\naff16 {r['aff16']:.2f} | QED {r['QED']:.2f}\nhERG {r['hERG']:.2f} | AMES {r['AMES']:.2f}")
img=Draw.MolsToGridImage(mols, molsPerRow=3, subImgSize=(520,420), legends=legends, useSVG=False)
img.save(os.path.join(PROJ, "final_candidates_ex16.png"))

summary = [
 f"ex16 rows: {len(rows)}",
 f"ex8 vs ex16 Spearman: {rho:.3f}",
 f"top100 overlap (ex8 vs ex16): {overlap}/100",
 f"mean affinity ex8: {float(np.nanmean(ex8)):.2f} -> ex16: {float(np.mean(ex16)):.2f} kcal/mol",
 f"ADMET hard pass: {int(hard.sum())}/{len(df)}",
 f"final: {', '.join(fin['chembl_id'].tolist())}",
]
open(os.path.join(PROJ,"analysis_summary.txt"),"w",encoding="utf-8").write("\n".join(summary))
print("DONE", flush=True)
