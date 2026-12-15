import os, glob, csv
from rdkit import Chem

SRC = r"C:\Users\LG\docking_project_egfr_ex16"
OUT = r"C:\Users\LG\docking_project_egfr_ex16\analysis"
IDS = ["CHEMBL5798593","CHEMBL5808833","CHEMBL5927769","CHEMBL5918296","CHEMBL5977882","CHEMBL6057219","CHEMBL2032379"]
os.makedirs(os.path.join(OUT,"poses"), exist_ok=True)
os.makedirs(os.path.join(OUT,"complexes"), exist_ok=True)

receptor_lines = [l.rstrip("\n") for l in open(os.path.join(SRC,"receptor.pdb"), encoding="utf-8") if l.startswith("ATOM")]
receptor_lines.append("END")

def lig_pdb_block(mol, resname="UNL"):
    mol = Chem.Mol(mol)
    mol.SetProp("_Name", mol.GetProp("_Name"))
    block = Chem.MolToPDBBlock(mol)
    out=[]
    for l in block.splitlines():
        if l.startswith(("ATOM","HETATM")):
            l = l[:17] + f"{resname:>3}" + l[20:]
            out.append(l)
    out.append("END")
    return out

found={}
for f in sorted(glob.glob(os.path.join(SRC,"poses","*_docked.sdf"))):
    supp = Chem.SDMolSupplier(f, sanitize=True, removeHs=False)
    for mol in supp:
        if mol is None: continue
        name = mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
        if name in IDS and name not in found:
            found[name]=mol
    if len(found)==len(IDS): break

print("found", sorted(found), flush=True)

props_seen=set()
for i in IDS:
    mol = found[i]
    for p in mol.GetPropNames(): props_seen.add(p)
    w = Chem.SDWriter(os.path.join(OUT,"poses",f"{i}.sdf")); w.write(mol); w.close()
    lig = lig_pdb_block(mol)
    with open(os.path.join(OUT,"complexes",f"{i}.pdb"),"w",encoding="utf-8") as f:
        f.write("\n".join(receptor_lines + lig) + "\n")
print("sdf props:", sorted(props_seen), flush=True)

# crystal erlotinib complex
cry = Chem.MolFromMolFile(os.path.join(SRC,"crystal_ligand.sdf"), removeHs=False)
cry.SetProp("_Name","erlotinib_crystal")
w = Chem.SDWriter(os.path.join(OUT,"poses","erlotinib_crystal.sdf")); w.write(cry); w.close()
lig = lig_pdb_block(cry, "ERL")
with open(os.path.join(OUT,"complexes","erlotinib_crystal.pdb"),"w",encoding="utf-8") as f:
    f.write("\n".join(receptor_lines + lig) + "\n")
print("wrote erlotinib_crystal complex", flush=True)

with open(os.path.join(OUT,"pose_sd_props.txt"),"w",encoding="utf-8") as f:
    for p in sorted(props_seen): f.write(p+"\n")
