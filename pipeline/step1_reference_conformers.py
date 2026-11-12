"""
Step 1: Generate 3D conformers (RDKit ETKDG + MMFF) for:
  - every molecule listed under `reference_molecules` in the config
  - the parent molecule of every entry under `targets`
    (parent = core_smiles with the `parent_combo` fragments inserted)

These conformers serve as:
  - the reference set against which derivative similarity is scored
    (reference_molecules)
  - a sanity-check / record of the unmodified starting compounds (parents)

Output: <output_dir>/step1_reference_conformers/<name>.sdf  (one per molecule)
        <output_dir>/step1_reference_conformers/summary.csv
"""

import os
import sys
import csv
import argparse
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, Descriptors

sys.path.insert(0, os.path.dirname(__file__))
from common import load_config, ensure_dir, embed_and_optimize, build_derivative


def main(config_path):
    cfg = load_config(config_path)
    out_dir = ensure_dir(os.path.join(cfg["output_dir"], "step1_reference_conformers"))

    num_confs = cfg.get("num_confs_reference", 10)
    seed = cfg.get("random_seed", 42)

    molecules = {}

    # reference molecules
    for ref in cfg.get("reference_molecules", []):
        molecules[ref["name"]] = ref["smiles"]

    # parent of each target (core + parent_combo fragments)
    for tgt in cfg.get("targets", []):
        name = tgt["name"]
        core_smiles = tgt["core_smiles"]
        parent_combo = tgt["parent_combo"]  # {site: fragment_name}

        # resolve fragment_name -> smiles using the fragments section
        site_frag_smiles = {}
        for site, frag_name in parent_combo.items():
            site_key = str(site)
            available = [f["name"] for f in cfg["fragments"].get(site_key, [])]
            if frag_name not in available:
                raise SystemExit(
                    "ERROR: target '{}' has parent_combo site {} = '{}', but "
                    "that fragment is not in the library for that site.\n"
                    "The parent substituent must stay in `fragments` even when "
                    "no derivative uses it, because the parent is built as a "
                    "reference conformer.\nAvailable at site {}: {}".format(
                        name, site_key, frag_name, site_key, ", ".join(available))
                )
            frag_entry = next(
                f for f in cfg["fragments"][site_key] if f["name"] == frag_name
            )
            site_frag_smiles[site_key] = frag_entry["smiles"]

        parent_mol = build_derivative(core_smiles, site_frag_smiles)
        parent_smiles = Chem.MolToSmiles(parent_mol)
        molecules[f"{name}__PARENT"] = parent_smiles

    summary_rows = []
    for name, smiles in molecules.items():
        print(f"Processing {name} ...")
        mol3d, energy = embed_and_optimize(smiles, num_confs=num_confs, seed=seed)
        if mol3d is None:
            print(f"  FAILED to embed {name}")
            summary_rows.append({"name": name, "smiles": smiles, "status": "FAILED"})
            continue

        out_path = os.path.join(out_dir, f"{name}.sdf")
        writer = Chem.SDWriter(out_path)
        mol3d.SetProp("_Name", name)
        mol3d.SetProp("SMILES", smiles)
        mol3d.SetProp("MMFF_Energy_kcal_mol", f"{energy:.3f}")
        writer.write(mol3d)
        writer.close()

        mol_noH = Chem.RemoveHs(mol3d)
        summary_rows.append({
            "name": name,
            "smiles": smiles,
            "formula": rdMolDescriptors.CalcMolFormula(mol_noH),
            "MW": round(Descriptors.MolWt(mol_noH), 2),
            "heavy_atoms": mol_noH.GetNumHeavyAtoms(),
            "MMFF_energy_kcal_mol": round(energy, 3),
            "sdf_file": out_path,
            "status": "OK",
        })
        print(f"  -> OK  ({rdMolDescriptors.CalcMolFormula(mol_noH)}, "
              f"MW={Descriptors.MolWt(mol_noH):.2f})")

    csv_path = os.path.join(out_dir, "summary.csv")
    fieldnames = sorted(set(k for r in summary_rows for k in r.keys()))
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(summary_rows)

    print(f"\nDone. Summary: {csv_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("config", help="Path to pipeline config YAML")
    args = parser.parse_args()
    main(args.config)
