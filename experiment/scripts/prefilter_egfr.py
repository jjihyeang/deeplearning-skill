import os
import csv
import time
import hashlib
import argparse
from collections import Counter
from multiprocessing import Pool, freeze_support

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors, AllChem, DataStructs
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

INPUT = r"C:\Users\LG\Documents\딥러닝\chembl_37_id_smiles.txt"
OUT_DIR = r"C:\Users\LG\docking_project"
CAND_CSV = os.path.join(OUT_DIR, "egfr_candidates.csv")
FINAL_TXT = r"C:\Users\LG\docking_project_egfr\chembl_37_egfr_filtered.txt"
STATS = os.path.join(OUT_DIR, "egfr_filter_stats.txt")

REF_SMILES = [
    "C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1",                      # erlotinib
    "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",                    # gefitinib
    "C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)C",    # osimertinib
    "CS(=O)(=O)CCNCc1ccc(-c2ccc3ncnc(Nc4ccc(OCc5cccc(F)c5)c(Cl)c4)c3c2)o1",  # lapatinib
    "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1O[C@H]1CCOC1",     # afatinib
    "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1NC(=O)/C=C/CN1CCCCC1",            # dacomitinib
]

CATALOG = None
REF_FPS = None


def init_worker():
    global CATALOG, REF_FPS
    p = FilterCatalogParams()
    p.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    CATALOG = FilterCatalog(p)
    REF_FPS = []
    for smi in REF_SMILES:
        m = Chem.MolFromSmiles(smi)
        if m is not None:
            REF_FPS.append(AllChem.GetMorganFingerprintAsBitVect(m, 2, nBits=2048))


def process_chunk(lines):
    lfc = rdMolStandardize.LargestFragmentChooser()
    unch = rdMolStandardize.Uncharger()
    out = []
    c = Counter()
    for raw in lines:
        parts = raw.rstrip("\n").split("\t")
        if len(parts) < 2:
            c["bad_line"] += 1
            continue
        cid, smi = parts[0].strip(), parts[1].strip()
        if not cid or not smi:
            c["bad_line"] += 1
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            c["invalid"] += 1
            continue
        try:
            mol = lfc.choose(mol)
            mol = unch.uncharge(mol)
        except Exception:
            pass
        if mol is None or mol.GetNumAtoms() < 5:
            c["invalid"] += 1
            continue
        try:
            mw = Descriptors.MolWt(mol)
            logp = Descriptors.MolLogP(mol)
            hbd = rdMolDescriptors.CalcNumHBD(mol)
            hba = rdMolDescriptors.CalcNumHBA(mol)
            rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
            tpsa = rdMolDescriptors.CalcTPSA(mol)
        except Exception:
            c["desc_fail"] += 1
            continue
        if mw < 200 or mw > 600:
            c["mw"] += 1
            continue
        if logp < -1 or logp > 5:
            c["logp"] += 1
            continue
        if hbd > 5 or hba > 10 or rot > 10 or tpsa > 140:
            c["props"] += 1
            continue
        try:
            if CATALOG.HasMatch(mol):
                c["pains"] += 1
                continue
        except Exception:
            c["pains_fail"] += 1
            continue
        fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
        sim = max(DataStructs.TanimotoSimilarity(fp, r) for r in REF_FPS)
        if sim < 0.20:
            c["sim_lt_020"] += 1
            continue
        canon = Chem.MolToSmiles(mol, canonical=True)
        try:
            scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or "ACYCLIC"
        except Exception:
            scaffold = "ACYCLIC"
        out.append((cid, canon, float(sim), float(mw), float(logp), hbd, hba, rot, float(tpsa), scaffold))
        c["candidates"] += 1
    return out, dict(c)


def chunked(path, size, skip=0):
    with open(path, "r", encoding="utf-8") as f:
        f.readline()
        for _ in range(skip):
            if not f.readline():
                return
        buf = []
        for line in f:
            buf.append(line)
            if len(buf) >= size:
                yield buf
                buf = []
        if buf:
            yield buf


def select_at(rows, th, target, cap):
    selected = [r for r in rows if r[2] >= th]
    per = Counter()
    picked = []
    for r in selected:
        scaf = r[9]
        lim = 500 if scaf == "ACYCLIC" else cap
        if per[scaf] >= lim:
            continue
        per[scaf] += 1
        picked.append(r)
        if len(picked) >= target:
            break
    if len(picked) < target:
        have = {r[0] for r in picked}
        for r in selected:
            if r[0] in have:
                continue
            picked.append(r)
            if len(picked) >= target:
                break
    return picked


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--target", type=int, default=90000)
    ap.add_argument("--cap", type=int, default=25)
    ap.add_argument("--chunk", type=int, default=4000)
    ap.add_argument("--max_chunks", type=int, default=0)
    ap.add_argument("--skip_lines", type=int, default=0)
    args = ap.parse_args()

    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(os.path.dirname(FINAL_TXT), exist_ok=True)

    t0 = time.time()
    totals = Counter()
    best = {}
    n_chunks = 0
    with Pool(processes=args.workers, initializer=init_worker) as pool:
        for out, c in pool.imap_unordered(process_chunk, chunked(INPUT, args.chunk, args.skip_lines)):
            n_chunks += 1
            totals.update(c)
            for row in out:
                h = hashlib.sha1(row[1].encode("utf-8")).digest()
                old = best.get(h)
                if old is None or row[2] > old[2]:
                    best[h] = row
            if n_chunks % 25 == 0:
                print(f"[{n_chunks} chunks] unique_candidates={len(best)} elapsed={time.time()-t0:.0f}s", flush=True)
            if args.max_chunks and n_chunks >= args.max_chunks:
                break

    rows = list(best.values())
    rows.sort(key=lambda r: -r[2])
    with open(CAND_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["chembl_id", "smiles", "similarity", "mw", "logp", "hbd", "hba", "rotb", "tpsa", "scaffold"])
        w.writerows(rows)

    counts = {th: sum(1 for r in rows if r[2] >= th) for th in (0.20, 0.25, 0.30, 0.35, 0.40, 0.45)}

    picked = []
    th = 0.20
    for t in (0.45, 0.40, 0.35, 0.30, 0.25, 0.20):
        p = select_at(rows, t, args.target, args.cap)
        if len(p) >= args.target:
            picked = p
            th = t
            break
    if not picked:
        th = 0.20
        picked = select_at(rows, th, args.target, args.cap)

    picked.sort(key=lambda r: -r[2])
    with open(FINAL_TXT, "w", encoding="utf-8") as f:
        f.write("chembl_id\tsmiles\n")
        for r in picked:
            f.write(f"{r[0]}\t{r[1]}\n")

    with open(STATS, "w", encoding="utf-8") as f:
        f.write(f"elapsed_s\t{time.time()-t0:.1f}\n")
        f.write(f"unique_candidates\t{len(rows)}\n")
        for t in sorted(counts):
            f.write(f"count_sim_ge_{t:.2f}\t{counts[t]}\n")
        f.write(f"threshold_used\t{th}\n")
        f.write(f"selected\t{len(picked)}\n")
        f.write(f"unique_scaffolds_selected\t{len(set(r[9] for r in picked))}\n")
        f.write("filter_counts\t" + str(dict(totals)) + "\n")

    print("DONE", flush=True)
    print(f"unique_candidates={len(rows)} counts={counts} threshold={th} selected={len(picked)}", flush=True)
    print(f"final={FINAL_TXT}", flush=True)


if __name__ == "__main__":
    freeze_support()
    main()
