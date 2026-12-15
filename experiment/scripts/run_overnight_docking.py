import os
import sys
import csv
import json
import time
import ctypes
import subprocess
import argparse
from datetime import datetime, timedelta
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors

RESULT_FIELDS = ["batch", "chembl_id", "affinity_kcal_mol", "cnn_score", "cnn_affinity", "cnn_vs", "smiles"]
SKIP_FIELDS = ["line_index", "chembl_id", "reason", "smiles"]


def prevent_sleep(enable=True):
    """Prevent Windows idle sleep while the long-running docking script is active."""
    try:
        ES_CONTINUOUS = 0x80000000
        ES_SYSTEM_REQUIRED = 0x00000001
        if enable:
            ctypes.windll.kernel32.SetThreadExecutionState(ES_CONTINUOUS | ES_SYSTEM_REQUIRED)
        else:
            ctypes.windll.kernel32.SetThreadExecutionState(ES_CONTINUOUS)
    except Exception:
        pass


def load_done_ids(master_csv):
    done = set()
    if os.path.exists(master_csv):
        with open(master_csv, "r", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                if row.get("chembl_id"):
                    done.add(row["chembl_id"])
    return done


def append_csv(path, fieldnames, rows):
    if not rows:
        return
    write_header = not os.path.exists(path) or os.path.getsize(path) == 0
    with open(path, "a", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        if write_header:
            w.writeheader()
        w.writerows(rows)


def save_state(state_file, state):
    with open(state_file, "w", encoding="utf-8") as f:
        json.dump(state, f, indent=2, ensure_ascii=False)


def run_gnina_chunk(project_dir, batch_name, chunk_mols, cid_to_smi, master_csv, master_poses_sdf, exhaustiveness=8):
    chunk_in_name = "_tmp_ov_in.sdf"
    chunk_out_name = "_tmp_ov_out.sdf"
    chunk_in = os.path.join(project_dir, chunk_in_name)
    chunk_out = os.path.join(project_dir, chunk_out_name)

    w = Chem.SDWriter(chunk_in)
    for m in chunk_mols:
        w.write(m)
    w.close()

    if os.path.exists(chunk_out):
        try:
            os.remove(chunk_out)
        except OSError:
            pass

    t0 = time.time()
    cmd = [
        "docker", "run", "--rm",
        "--cpus=12",
        "-v", f"{project_dir}:/data",
        "-w", "/data",
        "gnina/gnina", "gnina",
        "-r", "receptor.pdb",
        "-l", chunk_in_name,
        "--autobox_ligand", "crystal_ligand.sdf",
        "-o", chunk_out_name,
        "--cpu", "12",
        "--num_modes", "1",
        "--exhaustiveness", str(exhaustiveness),
        "--no_gpu"
    ]
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace")
    dt = time.time() - t0
    if res.returncode != 0:
        print(f"  [ERROR] GNINA exited with code {res.returncode} in {dt:.1f}s", flush=True)
        print(res.stdout[-500:] if res.stdout else "", flush=True)
        raise RuntimeError(f"GNINA failed with exit code {res.returncode}")

    rows = []
    if os.path.exists(chunk_out):
        with open(chunk_out, "r", encoding="utf-8", errors="replace") as fin, \
             open(master_poses_sdf, "a", encoding="utf-8") as fout:
            fout.write(fin.read())

        suppl = Chem.SDMolSupplier(chunk_out, sanitize=False)
        for m in suppl:
            if m:
                cid = m.GetProp("_Name") if m.HasProp("_Name") else ""
                props = m.GetPropsAsDict()
                rows.append({
                    "batch": batch_name,
                    "chembl_id": cid,
                    "affinity_kcal_mol": props.get("minimizedAffinity", ""),
                    "cnn_score": props.get("CNNscore", ""),
                    "cnn_affinity": props.get("CNNaffinity", ""),
                    "cnn_vs": props.get("CNN_VS", ""),
                    "smiles": cid_to_smi.get(cid, m.GetProp("SMILES") if m.HasProp("SMILES") else "")
                })
        del suppl

    append_csv(master_csv, RESULT_FIELDS, rows)

    for tmp in (chunk_in, chunk_out):
        if os.path.exists(tmp):
            try:
                os.remove(tmp)
            except OSError:
                pass

    return len(rows), dt


def main():
    parser = argparse.ArgumentParser(description="Continuous Thorough GNINA Docking until deadline")
    parser.add_argument("--deadline", type=str, default="2026-12-02 09:20:00", help="Stop starting new chunks after YYYY-MM-DD HH:MM:SS")
    parser.add_argument("--exhaustiveness", type=int, default=8)
    parser.add_argument("--chunk_size", type=int, default=15)
    parser.add_argument("--slice_lines", type=int, default=50, help="Lines per file slice after Batch 1")
    parser.add_argument("--input_file", type=str, default=r"C:\Users\LG\Documents\딥러닝\chembl_37_id_smiles.txt")
    parser.add_argument("--project_dir", type=str, default=r"C:\Users\LG\docking_project")
    args = parser.parse_args()

    deadline_dt = datetime.strptime(args.deadline, "%Y-%m-%d %H:%M:%S")
    project_dir = os.path.abspath(args.project_dir)
    poses_dir = os.path.join(project_dir, "poses")
    os.makedirs(poses_dir, exist_ok=True)

    state_file = os.path.join(project_dir, "state.json")
    master_csv = os.path.join(project_dir, "docking_master_results.csv")
    skipped_csv = os.path.join(project_dir, "docking_skipped.csv")
    rem_sdf = os.path.join(project_dir, "batch_0000000_0000400_remaining.sdf")

    state = {
        "current_index": 0,
        "total_processed": 0,
        "batches_completed": 0,
        "history": []
    }
    if os.path.exists(state_file):
        with open(state_file, "r", encoding="utf-8") as f:
            state = json.load(f)

    done_ids = load_done_ids(master_csv)
    skipped_ids = load_done_ids(skipped_csv)
    prevent_sleep(True)

    print("=" * 65, flush=True)
    print(f"  GNINA Thorough Continuous Docking (exhaustiveness={args.exhaustiveness}, cpu=12)", flush=True)
    print(f"  Start Time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    print(f"  Deadline:   {deadline_dt.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    print(f"  Already Docked: {len(done_ids)} molecules", flush=True)
    print("=" * 65, flush=True)

    session_docked = 0
    try:
        # Phase 1: Finish remaining molecules from Batch 1 (0..400)
        if state.get("current_index", 0) < 400 and os.path.exists(rem_sdf):
            rem_mols = []
            cid_to_smi = {}
            for m in Chem.SDMolSupplier(rem_sdf, sanitize=False):
                if m:
                    cid = m.GetProp("_Name") if m.HasProp("_Name") else ""
                    if cid and cid not in done_ids:
                        cid_to_smi[cid] = m.GetProp("SMILES") if m.HasProp("SMILES") else ""
                        rem_mols.append(m)

            print(f"\n[Phase 1] Finishing Batch 1 remaining: {len(rem_mols)} molecules", flush=True)
            poses_b1 = os.path.join(poses_dir, "batch_0000000_0000400_rem_docked.sdf")
            for idx in range(0, len(rem_mols), args.chunk_size):
                if datetime.now() >= deadline_dt:
                    print("\n[DEADLINE] Reached deadline during Phase 1.", flush=True)
                    return
                chunk = rem_mols[idx : idx + args.chunk_size]
                n_ok, dt = run_gnina_chunk(
                    project_dir, "batch_0000000_0000400_rem", chunk, cid_to_smi,
                    master_csv, poses_b1, exhaustiveness=args.exhaustiveness
                )
                session_docked += n_ok
                done_ids = load_done_ids(master_csv)
                print(f"  [Batch 1 Rem {idx+1}-{min(idx+args.chunk_size, len(rem_mols))}/{len(rem_mols)}] Docked {n_ok}/{len(chunk)} in {dt:.1f}s | Total saved: {len(done_ids)}", flush=True)

            # All Batch 1 molecules completed
            state["current_index"] = 400
            state["total_processed"] = len(done_ids)
            state["batches_completed"] = max(state.get("batches_completed", 0), 1)
            state["history"].append({
                "batch": "batch_0000000_0000400",
                "start_idx": 0,
                "end_idx": 400,
                "docked_count": len(done_ids),
                "completed_at": datetime.now().strftime("%Y-%m-%d %H:%M:%S")
            })
            save_state(state_file, state)
            print(f"\n[Phase 1 Complete] Batch 1 (0~400) 100% done! Total saved: {len(done_ids)}", flush=True)

        # Phase 2: Stream subsequent slices from chembl_37_id_smiles.txt
        params = AllChem.ETKDGv3()
        params.maxIterations = 100

        with open(args.input_file, "r", encoding="utf-8") as f:
            f.readline()  # header
            cur_idx = state.get("current_index", 0)
            for _ in range(cur_idx):
                f.readline()

            while datetime.now() < deadline_dt:
                slice_start = cur_idx
                lines = []
                for _ in range(args.slice_lines):
                    line = f.readline()
                    if not line:
                        break
                    lines.append(line)

                if not lines:
                    print("\n[EOF] Reached end of ChEMBL file!", flush=True)
                    break

                slice_end = slice_start + len(lines)
                batch_name = f"batch_{slice_start:07d}_{slice_end:07d}"
                poses_file = os.path.join(poses_dir, f"{batch_name}_docked.sdf")

                mols = []
                cid_to_smi = {}
                skipped_rows = []

                for offset, raw in enumerate(lines):
                    line_idx = slice_start + offset
                    parts = raw.strip().split("\t")
                    if len(parts) < 2:
                        continue
                    cid, smi = parts[0], parts[1]
                    if cid in done_ids or cid in skipped_ids:
                        continue

                    mol = Chem.MolFromSmiles(smi)
                    if mol is None:
                        skipped_rows.append({"line_index": line_idx, "chembl_id": cid, "reason": "InvalidSMILES", "smiles": smi})
                        skipped_ids.add(cid)
                        continue

                    mw = Descriptors.MolWt(mol)
                    heavy = mol.GetNumHeavyAtoms()
                    rot = rdMolDescriptors.CalcNumRotatableBonds(mol)

                    if mw > 700:
                        skipped_rows.append({"line_index": line_idx, "chembl_id": cid, "reason": f"MW>{mw:.1f}", "smiles": smi})
                        skipped_ids.add(cid)
                        continue
                    if heavy > 55:
                        skipped_rows.append({"line_index": line_idx, "chembl_id": cid, "reason": f"HeavyAtoms={heavy}>55", "smiles": smi})
                        skipped_ids.add(cid)
                        continue
                    if rot > 15:
                        skipped_rows.append({"line_index": line_idx, "chembl_id": cid, "reason": f"RotBonds={rot}>15", "smiles": smi})
                        skipped_ids.add(cid)
                        continue

                    try:
                        mol_h = Chem.AddHs(mol)
                        if AllChem.EmbedMolecule(mol_h, params) == 0:
                            try:
                                AllChem.MMFFOptimizeMolecule(mol_h, maxIters=200)
                            except Exception:
                                pass
                            mol_h.SetProp("_Name", cid)
                            mol_h.SetProp("SMILES", smi)
                            cid_to_smi[cid] = smi
                            mols.append(mol_h)
                        else:
                            skipped_rows.append({"line_index": line_idx, "chembl_id": cid, "reason": "EmbedFailed", "smiles": smi})
                            skipped_ids.add(cid)
                    except Exception:
                        skipped_rows.append({"line_index": line_idx, "chembl_id": cid, "reason": "EmbedException", "smiles": smi})
                        skipped_ids.add(cid)

                append_csv(skipped_csv, SKIP_FIELDS, skipped_rows)
                print(f"\n[Slice {slice_start}~{slice_end}] Prepared {len(mols)} drug-like ligands (skipped {len(skipped_rows)})", flush=True)

                slice_docked = 0
                completed_entire_slice = True
                for idx in range(0, len(mols), args.chunk_size):
                    if datetime.now() >= deadline_dt:
                        print(f"\n[DEADLINE] Reached deadline mid-slice ({slice_docked}/{len(mols)} docked in this slice).", flush=True)
                        completed_entire_slice = False
                        break
                    chunk = mols[idx : idx + args.chunk_size]
                    n_ok, dt = run_gnina_chunk(
                        project_dir, batch_name, chunk, cid_to_smi,
                        master_csv, poses_file, exhaustiveness=args.exhaustiveness
                    )
                    slice_docked += n_ok
                    session_docked += n_ok
                    done_ids = load_done_ids(master_csv)
                    print(f"  [{batch_name} {idx+1}-{min(idx+args.chunk_size, len(mols))}/{len(mols)}] Docked {n_ok}/{len(chunk)} in {dt:.1f}s ({dt/max(n_ok,1):.1f}s/mol) | Total saved: {len(done_ids)}", flush=True)

                if not completed_entire_slice:
                    # Don't advance current_index past unfinished molecules; done_ids prevents re-docking finished ones
                    break

                cur_idx = slice_end
                state["current_index"] = cur_idx
                state["total_processed"] = len(done_ids)
                state["batches_completed"] = state.get("batches_completed", 0) + 1
                state["history"].append({
                    "batch": batch_name,
                    "start_idx": slice_start,
                    "end_idx": slice_end,
                    "docked_count": slice_docked,
                    "skipped_count": len(skipped_rows),
                    "completed_at": datetime.now().strftime("%Y-%m-%d %H:%M:%S")
                })
                save_state(state_file, state)

    finally:
        prevent_sleep(False)

    print("\n" + "=" * 65, flush=True)
    print("  SESSION SUMMARY", flush=True)
    print(f"  End Time:           {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    print(f"  Docked This Run:    {session_docked} molecules", flush=True)
    print(f"  Total Saved in CSV: {len(load_done_ids(master_csv))} molecules", flush=True)
    print(f"  Next File Index:    {state.get('current_index', 0)}", flush=True)
    print("=" * 65, flush=True)


if __name__ == "__main__":
    main()
