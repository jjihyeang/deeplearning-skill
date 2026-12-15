import csv, re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

BASE = r"C:\Users\LG\docking_project_egfr_ex16\analysis"
rows = list(csv.DictReader(open(BASE + r"\pose_interactions.csv", encoding="utf-8")))
summary = {r["cid"]: r for r in csv.DictReader(open(BASE + r"\pose_contact_summary.csv", encoding="utf-8"))}

ORDER = ["CHEMBL5798593","CHEMBL5808833","CHEMBL5927769","CHEMBL5918296","CHEMBL5977882","CHEMBL6057219","CHEMBL2032379","erlotinib_crystal"]
AFF = {"CHEMBL5798593":-10.73,"CHEMBL5808833":-11.17,"CHEMBL5927769":-10.53,"CHEMBL5918296":-9.89,"CHEMBL5977882":-10.23,"CHEMBL6057219":-10.49,"CHEMBL2032379":-9.16,"erlotinib_crystal":None}
MODERN = {721:745,766:790,769:793,831:855,773:797,694:718,719:743,820:844,772:796,702:726,764:788,830:854}

pres = {}  # (cid,resi) -> dict
resis = set()
for r in rows:
    m = re.match(r"([A-Z]{3})(\d+)", r["res"])
    if not m: continue
    resn, resi = m.group(1), int(m.group(2))
    if r["type"] == "H-bond": t = "hb"
    elif r["type"] == "pi-stack": t = "pi"
    elif r["type"] == "hydrophobic":
        n = float(r["dist"])
        if n < 3: continue
        t = "hyd"
    else: continue
    pres.setdefault((r["cid"], resi), {})[t] = float(r["dist"])
    pres[(r["cid"], resi)]["resn"] = resn
    resis.add(resi)

resis = sorted(resis)
# drop residues present in only one structure unless H-bond/pi
keep=[]
for resi in resis:
    cids=[c for c in ORDER if (c,resi) in pres]
    has_spec=any("hb" in pres[(c,resi)] or "pi" in pres[(c,resi)] for c in cids)
    if has_spec or len(cids)>=3: keep.append(resi)
resis=keep

fig, ax = plt.subplots(figsize=(14, 6.2), dpi=300)
for yi, cid in enumerate(ORDER):
    for resi in resis:
        d = pres.get((cid,resi))
        if not d: continue
        xi = resis.index(resi)
        if "hb" in d:
            ax.scatter(xi, yi+0.20, s=110, c="#1f3b73", marker="o", zorder=3)
        if "pi" in d:
            ax.scatter(xi, yi, s=100, c="#2e7d32", marker="s", zorder=3)
        if "hyd" in d:
            ax.scatter(xi, yi-0.20, s=20+12*d["hyd"], c="#e07b00", marker="^", alpha=0.55, zorder=2)

labels=[]
for resi in resis:
    resn = next(pres[(c,resi)]["resn"] for c in ORDER if (c,resi) in pres)
    if resi in MODERN:
        labels.append(f"{resn}{resi}\n({resi+0}->{MODERN[resi]})")
    else:
        labels.append(f"{resn}{resi}")
ax.set_xticks(range(len(resis))); ax.set_xticklabels(labels, fontsize=7.5, rotation=90)
ax.set_yticks(range(len(ORDER)))
ylabels=[]
for c in ORDER:
    if c=="erlotinib_crystal": ylabels.append("erlotinib\n(crystal)")
    elif c=="CHEMBL2032379": ylabels.append("CHEMBL2032379\n(control, -9.16)")
    else: ylabels.append(f"CHEMBL{c[6:]}\n({AFF[c]:.2f})")
ax.set_yticklabels(ylabels, fontsize=8.5)
ax.set_xlim(-0.7, len(resis)-0.3); ax.set_ylim(-0.7, len(ORDER)-0.3)
ax.grid(True, axis="x", color="#dddddd", lw=0.6, zorder=0)
ax.set_axisbelow(True)
ax.set_title("Protein-ligand interaction fingerprint, EGFR/1M17\n(1M17 residue numbering; UniProt/prepro numbering in brackets)", fontsize=10)

leg = [Line2D([0],[0], marker="o", color="w", markerfacecolor="#1f3b73", markersize=9, label="H-bond"),
       Line2D([0],[0], marker="s", color="w", markerfacecolor="#2e7d32", markersize=8, label="pi-stacking"),
       Line2D([0],[0], marker="^", color="w", markerfacecolor="#e07b00", markersize=9, label="hydrophobic (size ~ contacts)")]
ax.legend(handles=leg, loc="upper center", bbox_to_anchor=(0.5,-0.36), ncol=3, fontsize=9, frameon=False)
plt.tight_layout()
plt.savefig(BASE + r"\figs\interaction_barcode.png", bbox_inches="tight")
print("saved", len(resis), "residues")


