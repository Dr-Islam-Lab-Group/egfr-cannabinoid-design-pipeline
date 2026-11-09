"""
Step 4: Compute USRCAT (3D shape + pharmacophore) similarity between
each derivative (Step 3) and each molecule listed under
`reference_molecules` (Step 1).

For each derivative, reports:
  - similarity to each individual reference molecule (sim_<name>)
  - max similarity across references (sim_max)
  - mean similarity across references (sim_mean)
  - the reference giving the max similarity (best_match)

Output: <output_dir>/step4_similarity/derivative_similarity_scores.csv
"""

import os
import sys
import csv
import argparse
from rdkit.Chem.rdMolDescriptors import GetUSRCAT, GetUSRScore

sys.path.insert(0, os.path.dirname(__file__))
from common import load_config, ensure_dir, load_single_mol_sdf, load_multi_mol_sdf


def main(config_path):
    cfg = load_config(config_path)
    ref_dir = os.path.join(cfg["output_dir"], "step1_reference_conformers")
    deriv_dir = os.path.join(cfg["output_dir"], "step3_derivative_conformers")
    out_dir = ensure_dir(os.path.join(cfg["output_dir"], "step4_similarity"))

    ref_names = [r["name"] for r in cfg.get("reference_molecules", [])]
    if not ref_names:
        print("ERROR: no reference_molecules defined in config.")
        return

    # ---- load reference conformers + precompute USRCAT ----
    ref_usrcat = {}
    for name in ref_names:
        path = os.path.join(ref_dir, f"{name}.sdf")
        if not os.path.exists(path):
            print(f"  WARNING: reference SDF not found, skipping: {path}")
            continue
        mol = load_single_mol_sdf(path)
        if mol is None:
            print(f"  WARNING: could not load reference: {path}")
            continue
        ref_usrcat[name] = GetUSRCAT(mol)
        print(f"Loaded reference: {name}")

    if not ref_usrcat:
        print("ERROR: no usable reference conformers found.")
        return

    all_rows = []
    for tgt in cfg.get("targets", []):
        name = tgt["name"]
        sdf_path = os.path.join(deriv_dir, f"{name}_derivatives_3d.sdf")
        if not os.path.exists(sdf_path):
            print(f"  WARNING: derivative SDF not found, skipping: {sdf_path}")
            continue

        mols = load_multi_mol_sdf(sdf_path)
        print(f"\n{name}: {len(mols)} derivative conformers loaded")

        for mol in mols:
            deriv_id = mol.GetProp("_Name")
            smiles = mol.GetProp("SMILES")

            try:
                deriv_usrcat = GetUSRCAT(mol)
            except Exception as e:
                print(f"  USRCAT failed for {deriv_id}: {e}")
                continue

            sims = {ref_name: GetUSRScore(deriv_usrcat, ref_desc)
                    for ref_name, ref_desc in ref_usrcat.items()}

            sim_max = max(sims.values())
            sim_mean = sum(sims.values()) / len(sims)
            best_match = max(sims, key=sims.get)

            row = {
                "derivative_id": deriv_id,
                "target": name,
                "smiles": smiles,
                "sim_max": round(sim_max, 4),
                "sim_mean": round(sim_mean, 4),
                "best_match": best_match,
            }
            # carry over site_* properties
            for prop in mol.GetPropNames():
                if prop.startswith("site_"):
                    row[prop] = mol.GetProp(prop)
            for ref_name in ref_usrcat:
                row[f"sim_{ref_name}"] = round(sims[ref_name], 4)

            all_rows.append(row)

    if not all_rows:
        print("\nNo similarity scores computed.")
        return

    all_rows.sort(key=lambda r: (r["target"], -r["sim_max"]))

    csv_path = os.path.join(out_dir, "derivative_similarity_scores.csv")
    fieldnames = sorted(set(k for r in all_rows for k in r.keys()),
                         key=lambda x: (x not in
                                         ("derivative_id", "target", "smiles",
                                          "sim_max", "sim_mean", "best_match"), x))
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in all_rows:
            w.writerow({k: r.get(k, "") for k in fieldnames})

    print(f"\nDone. Similarity scores: {csv_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("config", help="Path to pipeline config YAML")
    args = parser.parse_args()
    main(args.config)
