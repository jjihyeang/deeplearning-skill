import os, csv, subprocess, sys
from rdkit import Chem

BASE = r"C:\Users\LG\docking_project_egfr_ex16\analysis"
FIG = os.path.join(BASE, "figs"); os.makedirs(FIG, exist_ok=True)
PMLDIR = os.path.join(BASE, "pymol"); os.makedirs(PMLDIR, exist_ok=True)
IDS = ["CHEMBL5798593","CHEMBL5808833","CHEMBL5927769","CHEMBL5918296","CHEMBL5977882","CHEMBL6057219","CHEMBL2032379","erlotinib_crystal"]
RES = {i:"UNL" for i in IDS}; RES["erlotinib_crystal"]="ERL"
NAMES={}
for _c in IDS:
    _m=Chem.MolFromMolFile(os.path.join(BASE,"poses",f"{_c}.sdf"),removeHs=False)
    _blk=Chem.MolToPDBBlock(_m)
    NAMES[_c]=[l[12:16].strip() for l in _blk.splitlines() if l.startswith(("ATOM","HETATM"))]

inter = list(csv.DictReader(open(os.path.join(BASE,"pose_interactions.csv"), encoding="utf-8")))
KEY = "721+766+769+831+694+702+719+772+820+844+773"

def parse_lig(s, cid):
    if not s.startswith("lig") or ":" not in s: return None
    idx = int(s.split(":")[0][3:])
    return NAMES[cid][idx-1]

def parse_prot(s):
    # "MET769:N" -> (769, "N")
    res, name = s.split(":")
    resi = int("".join(c for c in res if c.isdigit()))
    return resi, name

for cid in IDS:
    resn = RES[cid]
    lines = [
        "reinitialize",
        f"load {BASE}/complexes_h/{cid}.pdb, cplx",
        "bg_color white",
        "hide everything",
        "show cartoon, polymer",
        "set cartoon_transparency, 0.78",
        "color grey80, polymer",
        f"select lig, resn {resn}",
        f"select key, polymer and resi {KEY}",
        "select site, byres (polymer within 5.0 of lig)",
        "show sticks, lig",
        "hide sticks, hydrogens",
        "show sticks, key",
        
        "set stick_radius, 0.16",
        f"color green, lig and elem C",
        "color red, lig and elem O",
        "color blue, lig and elem N",
        "color yellow, lig and elem S",
        "color forest, lig and elem Cl",
        "color cyan, lig and elem F",
        "color slate, key and elem C",
        "color red, key and elem O",
        "color blue, key and elem N",
        "color yellow, key and elem S",
        "set dash_color, yellow",
        "set dash_width, 2.2",
        "set dash_gap, 0.25",
        "set label_size, 20",
        "set label_color, black",
        "set label_outline_color, white",
        f"label (key and name CA and resi 721+766+769+831), resn + resi",
    ]
    hbs = [r for r in inter if r["cid"]==cid and r["type"]=="H-bond"]
    for k, r in enumerate(hbs, 1):
        ligsel = f"lig and name {parse_lig(r['acceptor'], cid)}" if r["acceptor"].startswith("lig") else f"lig and name {parse_lig(r['donor'], cid)}"
        if r["acceptor"].startswith("lig"):
            resi, nm = parse_prot(r["donor"]); protsel = f"resi {resi} and name {nm}"
        else:
            resi, nm = parse_prot(r["acceptor"]); protsel = f"resi {resi} and name {nm}"
        lines.append(f"distance hb{k}, ({protsel}), ({ligsel})")
        lines.append(f"set label_size, 22, hb{k}")
    lines += [
        "orient lig",
        "zoom lig, 4.2",
        "set dash_radius, 0.09",
        "set dash_width, 3.5",
        "set ray_shadows, 0",
        "set antialias, 2",
        "set ray_opaque_background, 1",
        "ray 1800, 1400",
        f"png {FIG}/{cid}_pose.png, dpi=300",
        "quit",
    ]
    open(os.path.join(PMLDIR, f"{cid}.pml"), "w", encoding="utf-8").write("\n".join(lines)+"\n")

# overlay pml
ov = ["reinitialize", "bg_color white", "hide everything",
      f"load {BASE}/complexes_h/erlotinib_crystal.pdb, cplx",
      "show cartoon, polymer", "set cartoon_transparency, 0.85", "color grey85, polymer", "hide sticks, polymer"]
cols = {"CHEMBL5798593":"green","CHEMBL5808833":"magenta","CHEMBL5927769":"cyan","CHEMBL5918296":"orange","CHEMBL5977882":"purple","CHEMBL6057219":"yelloworange","CHEMBL2032379":"salmon"}
for cid in IDS:
    if cid == "erlotinib_crystal": continue
    ov.append(f"load {BASE}/poses/{cid}.sdf, {cid}")
    ov.append(f"show sticks, {cid}")
    ov.append(f"color {cols[cid]}, {cid} and elem C")
    ov.append(f"color red, {cid} and elem O")
    ov.append(f"color blue, {cid} and elem N")
ov += ["show sticks, cplx and resn ERL", "color grey30, cplx and elem C",
       "orient organic", "zoom organic, 3.5", "set ray_shadows, 0", "set antialias, 2",
       "ray 1800, 1400", f"png {FIG}/pose_overlay.png, dpi=300", "quit"]
open(os.path.join(PMLDIR, "overlay.pml"), "w", encoding="utf-8").write("\n".join(ov)+"\n")

# surface pml (best ligand)
sv = ["reinitialize", "bg_color white",
      f"load {BASE}/complexes_h/CHEMBL5798593.pdb, cplx", "hide everything",
      "show surface, polymer", "set transparency, 0.45", "color grey80, polymer",
      "show cartoon, polymer", "set cartoon_transparency, 0.9",
      "select lig, resn UNL", "show sticks, lig",
        "hide sticks, hydrogens", "color green, lig and elem C",
      "color red, lig and elem O", "color blue, lig and elem N",
      "orient lig", "zoom lig, 3.0", "set ray_shadows, 0", "ray 1800, 1400",
      f"png {FIG}/CHEMBL5798593_surface.png, dpi=300", "quit"]
open(os.path.join(PMLDIR, "surface.pml"), "w", encoding="utf-8").write("\n".join(sv)+"\n")
print("PML written")



