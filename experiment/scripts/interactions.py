import os, math, csv, json
import numpy as np
from rdkit import Chem

BASE = r"C:\Users\LG\docking_project_egfr_ex16\analysis"
REC = r"C:\Users\LG\docking_project_egfr_ex16\receptor.pdb"
IDS = ["CHEMBL5798593","CHEMBL5808833","CHEMBL5927769","CHEMBL5918296","CHEMBL5977882","CHEMBL6057219","CHEMBL2032379","erlotinib_crystal"]
RESNAME = {i:"UNL" for i in IDS}; RESNAME["erlotinib_crystal"]="ERL"

AA = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"}
DON = {("ARG","NE"),("ARG","NH1"),("ARG","NH2"),("LYS","NZ"),("HIS","ND1"),("HIS","NE2"),
       ("ASN","ND2"),("GLN","NE2"),("SER","OG"),("THR","OG1"),("TYR","OH"),("TRP","NE1"),("CYS","SG")}
ACC = {("ASP","OD1"),("ASP","OD2"),("GLU","OE1"),("GLU","OE2"),("ASN","OD1"),("GLN","OE1"),
       ("HIS","ND1"),("HIS","NE2"),("SER","OG"),("THR","OG1"),("TYR","OH"),("MET","SD"),("CYS","SG")}
ANTEC = {("ARG","NE"):"CD",("ARG","NH1"):"CZ",("ARG","NH2"):"CZ",("LYS","NZ"):"CE",
         ("HIS","ND1"):"CG",("HIS","NE2"):"CD2",("ASN","ND2"):"CG",("GLN","NE2"):"CD",
         ("SER","OG"):"CB",("THR","OG1"):"CB",("TYR","OH"):"CZ",("TRP","NE1"):"CD1",("CYS","SG"):"CB"}

def parse_pdb(path):
    atoms=[]
    for l in open(path, encoding="utf-8"):
        if l.startswith(("ATOM","HETATM")):
            if l[16] not in (" ","A"): continue
            name=l[12:16].strip(); resn=l[17:20].strip(); ch=l[21]; resi=int(l[22:26]); 
            x,y,z=float(l[30:38]),float(l[38:46]),float(l[46:54]); el=l[76:78].strip() or name[0]
            atoms.append(dict(name=name,resn=resn,ch=ch,resi=resi,xyz=np.array([x,y,z]),el=el.title(),idx=len(atoms)))
    return atoms

rec=parse_pdb(REC)
key=lambda a:(a["resn"],a["name"])
# backbone
bbN={(a["ch"],a["resi"]):a for a in rec if a["name"]=="N"}
ca={(a["ch"],a["resi"]):a for a in rec if a["name"]=="CA"}
bbO={(a["ch"],a["resi"]):a for a in rec if a["name"] in ("O","OXT")}
bbNset={id(a) for a in bbN.values()}; bbOset={id(a) for a in bbO.values()}
# antecedents
ante_idx={}
for a in rec:
    if (a["resn"],a["name"]) in ANTEC:
        tgt=ANTEC[(a["resn"],a["name"])]
        for b in rec:
            if b["resn"]==a["resn"] and b["resi"]==a["resi"] and b["name"]==tgt:
                ante_idx[id(a)]=id(b); break
# map for quick lookup
by_res={}
for a in rec:
    if a["resn"] in AA: by_res.setdefault((a["ch"],a["resi"],a["resn"]),{})[a["name"]]=a

def lig_atoms(mol):
    # explicit H
    mh=Chem.AddHs(mol, addCoords=True)
    conf=mh.GetConformer()
    ats=[]
    for a in mh.GetAtoms():
        p=conf.GetAtomPosition(a.GetIdx())
        ats.append(dict(idx=a.GetIdx(),el=a.GetSymbol(),xyz=np.array([p.x,p.y,p.z]),z=a.GetAtomicNum(),
                        aromatic=a.GetIsAromatic(),formal=a.GetFormalCharge(),heavy_nbrs=[n.GetIdx() for n in a.GetNeighbors() if n.GetAtomicNum()>1]))
    return mh, ats

def lig_don_acc(mh):
    donors=set(); accs=set()
    for a in mh.GetAtoms():
        z=a.GetAtomicNum(); h=a.GetTotalNumHs()
        if z in (7,8,16) and h>0:
            donors.add(a.GetIdx())
        if z==8:
            accs.add(a.GetIdx())
        if z==7 and h==0:
            amide=False
            for n in a.GetNeighbors():
                if n.GetAtomicNum()==6:
                    for bnd in n.GetBonds():
                        o=bnd.GetOtherAtom(n)
                        if o.GetAtomicNum()==8 and bnd.GetBondTypeAsDouble()==2.0:
                            amide=True
            if not amide: accs.add(a.GetIdx())
        if z==16: accs.add(a.GetIdx())
    return donors, accs

def angle(p,q,r):
    v1=p-q; v2=r-q
    c=np.dot(v1,v2)/(np.linalg.norm(v1)*np.linalg.norm(v2)+1e-9)
    return math.degrees(math.acos(max(-1,min(1,c))))

def ring_atoms(mol):
    rings=[]
    for ring in mol.GetRingInfo().AtomRings():
        if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            rings.append(list(ring))
    return rings

def ring_geom(ats, idxs):
    pts=np.array([ats[i]["xyz"] for i in idxs])
    c=pts.mean(0)
    u,s,vt=np.linalg.svd(pts-c)
    n=vt[2]; n=n/np.linalg.norm(n)
    return c,n,pts

PROT_RINGS={"PHE":["CG","CD1","CD2","CE1","CE2","CZ"],"TYR":["CG","CD1","CD2","CE1","CE2","CZ"],
            "TRP":["CG","CD1","CD2","NE1","CE2","CE3","CZ2","CZ3","CH2"],"HIS":["CG","ND1","CD2","CE1","NE2"]}

XREF=Chem.MolFromMolFile(os.path.join(BASE,"poses","erlotinib_crystal.sdf"),removeHs=False)
xref_pts=np.array([list(XREF.GetConformer().GetAtomPosition(i)) for i in range(XREF.GetNumAtoms())])

rows=[]; summary=[]
for cid in IDS:
    m=Chem.MolFromMolFile(os.path.join(BASE,"poses",f"{cid}.sdf"),removeHs=False,sanitize=True)
    mh,ats=lig_atoms(m)
    donors,accs=lig_don_acc(mh)
    heavy=[a for a in ats if a["z"]>1]
    out=[]
    # ligand donor -> protein acceptor
    for d in donors:
        if ats[d]["z"] not in (7,8,16): continue
        for b in rec:
            if id(b) in bbOset: ok=True
            elif (b["resn"],b["name"]) in ACC: ok=True
            elif b["resn"] in AA and b["name"]=="N": ok=True
            else: ok=False
            if not ok: continue
            cut=3.5 if b["el"] in ("N","O") else 4.0
            dist=np.linalg.norm(ats[d]["xyz"]-b["xyz"])
            if dist>cut: continue
            ant=[x for x in ats[d]["heavy_nbrs"]]
            ang=angle(ats[ant[0]]["xyz"],ats[d]["xyz"],b["xyz"]) if ant else 90.0
            if ang<90: continue
            out.append(dict(cid=cid,type="H-bond",donor=f"lig{ats[d]['idx']+1}:{ats[d]['el']}",acceptor=f"{b['resn']}{b['resi']}:{b['name']}",dist=dist,angle=ang,res=f"{b['resn']}{b['resi']}"))
    # protein donor -> ligand acceptor
    for a in rec:
        isN = a["name"]=="N" and a["resn"] in AA
        if not (isN or (a["resn"],a["name"]) in DON): continue
        for acc in accs:
            cut=3.5 if ats[acc]["el"] in ("N","O") else 4.0
            dist=np.linalg.norm(a["xyz"]-ats[acc]["xyz"])
            if dist>cut: continue
            if id(a) in ante_idx:
                b=[x for x in rec if x["idx"]==ante_idx[id(a)]]
                if not b: continue
                ang=angle(b[0]["xyz"],a["xyz"],ats[acc]["xyz"])
            elif isN:
                caa=ca.get((a["ch"],a["resi"]))
                if caa is None: continue
                ang=angle(caa["xyz"],a["xyz"],ats[acc]["xyz"])
            else:
                continue
            if ang<90: continue
            out.append(dict(cid=cid,type="H-bond",donor=f"{a['resn']}{a['resi']}:{a['name']}",acceptor=f"lig{ats[acc]['idx']+1}:{ats[acc]['el']}",dist=dist,angle=ang,res=f"{a['resn']}{a['resi']}"))
    # pi stacking
    lr=ring_atoms(m)
    for ri,ring in enumerate(lr):
        lc,ln,_=ring_geom(ats,ring)
        for (ch,resi,resn),names in by_res.items():
            if resn not in PROT_RINGS: continue
            pidx=[names[n]["idx"] for n in PROT_RINGS[resn] if n in names]
            if len(pidx)<5: continue
            ppts=np.array([rec[i]["xyz"] for i in pidx])
            pc=ppts.mean(0)
            if np.linalg.norm(lc-pc)>5.5: continue
            u,s,vt=np.linalg.svd(ppts-pc); pn=vt[2]; pn=pn/np.linalg.norm(pn)
            ang=math.degrees(math.acos(abs(np.dot(ln,pn))))
            if 30<ang<60: continue
            kind="parallel" if ang<=30 else "T-shaped"
            out.append(dict(cid=cid,type="pi-stack",donor=f"ligring{ri+1}",acceptor=f"{resn}{resi}",dist=float(np.linalg.norm(lc-pc)),angle=ang,res=f"{resn}{resi}",kind=kind))
    # hydrophobic contacts (per residue count)
    hc={}
    for a in heavy:
        if a["z"] not in (6,16,9,17,35,53): continue
        for b in rec:
            if b["el"] not in ("C","S"): continue
            if np.linalg.norm(a["xyz"]-b["xyz"])<=4.0:
                k=f"{b['resn']}{b['resi']}"; hc[k]=hc.get(k,0)+1
    for k,v in hc.items():
        if v>=3:
            out.append(dict(cid=cid,type="hydrophobic",donor="lig",acceptor=k,dist=float(v),angle=0.0,res=k,kind="contacts"))
    seen={}
    for r in out:
        k=(r["type"],r["donor"],r["acceptor"])
        if k not in seen or r["dist"]<seen[k]["dist"]: seen[k]=r
    out=list(seen.values())
    rows += out
    res_all=sorted(set(r["res"] for r in out if r["type"] in ("H-bond","pi-stack")), key=lambda s:(int(''.join(c for c in s if c.isdigit()) or 0)))
    hb_res=sorted(set(r["res"] for r in out if r["type"]=="H-bond"))
    # site overlap with crystal erlotinib
    pts=np.array([a["xyz"] for a in heavy])
    fr=float(np.mean([np.min(np.linalg.norm(xref_pts-p,axis=1))<=4.5 for p in pts]))
    cd=float(np.linalg.norm(pts.mean(0)-xref_pts.mean(0)))
    summary.append(dict(cid=cid,n_hbond=sum(1 for r in out if r["type"]=="H-bond"),
        n_pi=sum(1 for r in out if r["type"]=="pi-stack"),n_hydro=sum(1 for r in out if r["type"]=="hydrophobic"),
        hbond_res=";".join(hb_res), pi_res=";".join(sorted(set(r["res"] for r in out if r["type"]=="pi-stack"))),
        contact_res=";".join(res_all), overlap=fr, centroid_dist=cd))

with open(os.path.join(BASE,"pose_interactions.csv"),"w",newline="",encoding="utf-8") as f:
    w=csv.DictWriter(f,fieldnames=["cid","type","donor","acceptor","res","dist","angle","kind"])
    w.writeheader()
    for r in rows: w.writerow({k:(round(v,2) if isinstance(v,float) else v) for k,v in r.items() if k in w.fieldnames})

with open(os.path.join(BASE,"pose_contact_summary.csv"),"w",newline="",encoding="utf-8") as f:
    w=csv.DictWriter(f,fieldnames=list(summary[0].keys())); w.writeheader()
    for r in summary: w.writerow({k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()})

for r in summary:
    print(r["cid"], "HB",r["n_hbond"], r["hbond_res"], "| pi",r["n_pi"],r["pi_res"], "| overlap",round(r["overlap"],2), "| centroid",round(r["centroid_dist"],1))

