"""
Step 3: Generate 3D conformers (ETKDG + MMFF, lowest-energy retained)
for every derivative produced in Step 2.

Output: <output_dir>/step3_derivative_conformers/<target_name>_derivatives_3d.sdf
        <output_dir>/step3_derivative_conformers/conformer_summary.csv
"""

import os
import sys
import csv
import argparse
from rdkit import Chem

sys.path.insert(0, os.path.dirname(__file__))
from common import load_config, ensure_dir, embed_and_optimize


def main(config_path):
    cfg = load_config(config_path)
    in_csv = os.path.join(cfg["output_dir"], "step2_derivatives", "all_derivatives.csv")
    out_dir = ensure_dir(os.path.join(cfg["output_dir"], "step3_derivative_conformers"))

    num_confs = cfg.get("num_confs_derivative", 5)
    seed = cfg.get("random_seed", 42)

    if not os.path.exists(in_csv):
        print(f"ERROR: {in_csv} not found. Run step 2 first.")
        return

    rows = list(csv.DictReader(open(in_csv)))
    if not rows:
        print("No derivatives to process.")
        return

    targets = sorted(set(r["target"] for r in rows))
    writers = {}
    for t in targets:
        path = os.path.join(out_dir, f"{t}_derivatives_3d.sdf")
        writers[t] = Chem.SDWriter(path)

    summary_rows = []
    n_failed = 0

    for i, r in enumerate(rows, 1):
        deriv_id = r["derivative_id"]
        smiles = r["smiles"]
        target = r["target"]

        mol3d, energy = embed_and_optimize(smiles, num_confs=num_confs, seed=seed)
        if mol3d is None:
            print(f"  [{i}/{len(rows)}] FAILED embedding: {deriv_id}")
            n_failed += 1
            summary_rows.append({**r, "MMFF_energy_kcal_mol": "FAILED"})
            continue

        mol3d.SetProp("_Name", deriv_id)
        mol3d.SetProp("SMILES", smiles)
        for k, v in r.items():
            if k.startswith("site_"):
                mol3d.SetProp(k, str(v))
        mol3d.SetProp("MMFF_Energy_kcal_mol", f"{energy:.3f}")

        writers[target].write(mol3d)
        summary_rows.append({**r, "MMFF_energy_kcal_mol": round(energy, 3)})

        if i % 25 == 0:
            print(f"  [{i}/{len(rows)}] processed...")

    for w in writers.values():
        w.close()

    csv_path = os.path.join(out_dir, "conformer_summary.csv")
    fieldnames = sorted(set(k for r in summary_rows for k in r.keys()))
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in summary_rows:
            w.writerow({k: r.get(k, "") for k in fieldnames})

    print(f"\nDone. {len(rows) - n_failed}/{len(rows)} succeeded, {n_failed} failed.")
    print(f"Summary: {csv_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("config", help="Path to pipeline config YAML")
    args = parser.parse_args()
    main(args.config)
