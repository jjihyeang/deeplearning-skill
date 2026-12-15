import csv, os

PROJ = r"C:\Users\LG\docking_project_egfr"
MASTER = os.path.join(PROJ, "docking_master_results.csv")
CAND = r"C:\Users\LG\docking_project\egfr_candidates.csv"
OUTDIR = r"C:\Users\LG\docking_project_egfr_ex16"
OUT = os.path.join(OUTDIR, "top5k_ex16.txt")
MAP = os.path.join(OUTDIR, "top5k_ex16_ranked.csv")

REF_SMILES = {
 "C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1",
 "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
 "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)C",
 "CS(=O)(=O)CCNCc1ccc(-c2ccc3ncnc(Nc4ccc(OCc5cccc(F)c5)c(Cl)c4)c3c2)o1",
 "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1O[C@H]1CCOC1",
 "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1NC(=O)/C=C/CN1CCCCC1",
}
KNOWN = {"CHEMBL553","CHEMBL939","CHEMBL3353410","CHEMBL554","CHEMBL1173655","CHEMBL2110732"}

props = {}
for r in csv.DictReader(open(CAND, encoding="utf-8")):
    props[r["chembl_id"]] = r

rows = []
for r in csv.DictReader(open(MASTER, encoding="utf-8")):
    try:
        a=float(r["affinity_kcal_mol"]); ca=float(r["cnn_affinity"])
        cs=float(r["cnn_score"]); cv=float(r["cnn_vs"])
    except Exception:
        continue
    if a > 0 or ca <= 0: continue
    r.update(a=a, ca=ca, cs=cs, cv=cv)
    rows.append(r)

def pct(vals, hb):
    n=len(vals); order=sorted(range(n), key=lambda i: vals[i], reverse=hb)
    out=[0.0]*n
    for k,i in enumerate(order): out[i]=1.0-k/(n-1)
    return out

ra=pct([r["a"] for r in rows], False); rc=pct([r["ca"] for r in rows], True)
rv=pct([r["cv"] for r in rows], True); rs=pct([r["cs"] for r in rows], True)
for i,r in enumerate(rows):
    r["cons"]=0.40*ra[i]+0.35*rc[i]+0.15*rv[i]+0.10*rs[i]

cand=[r for r in rows if r["smiles"] not in REF_SMILES and r["chembl_id"] not in KNOWN]
cand.sort(key=lambda r: -r["cons"])

os.makedirs(OUTDIR, exist_ok=True)
picked=[]; per={}
CAP=3
for r in cand:
    sc=props.get(r["chembl_id"],{}).get("scaffold","NA")
    if per.get(sc,0) >= CAP: continue
    per[sc]=per.get(sc,0)+1
    picked.append(r)
    if len(picked)>=5000: break

with open(OUT,"w",encoding="utf-8",newline="") as f:
    f.write("chembl_id\tsmiles\n")
    for r in picked:
        f.write(f"{r['chembl_id']}\t{r['smiles']}\n")

with open(MAP,"w",encoding="utf-8",newline="") as f:
    w=csv.writer(f)
    w.writerow(["rank","chembl_id","affinity","cnn_affinity","cnn_score","cnn_vs","cons_pct","similarity","mw","logp","tpsa","scaffold"])
    for i,r in enumerate(picked,1):
        p=props.get(r["chembl_id"],{})
        w.writerow([i,r["chembl_id"],r["a"],r["ca"],r["cs"],r["cv"],round(r["cons"]*100,2),
                    p.get("similarity"),p.get("mw"),p.get("logp"),p.get("tpsa"),p.get("scaffold")])

print("picked",len(picked),"unique_scaffolds",len(per))
print("aff range",min(r["a"] for r in picked),max(r["a"] for r in picked))
print("WROTE",OUT)
