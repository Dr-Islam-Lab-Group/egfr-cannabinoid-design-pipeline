"""
Step 2: Enumerate derivatives for every entry in `targets`, by
combinatorial substitution of the fragment library defined in
`fragments` at each attachment site of the target's `core_smiles`.

Supports an arbitrary number of attachment sites (Site 1, Site 2, ...,
matching [*:1], [*:2], ... dummy atoms in core_smiles and in the
fragment SMILES).

If the full combinatorial product exceeds `max_derivatives_per_target`,
a random sample (seeded by `random_seed`) of that size is taken.

The exact `parent_combo` (the unmodified starting molecule) is excluded
from the derivative set.

Output: <output_dir>/step2_derivatives/<target_name>_derivatives.csv
        <output_dir>/step2_derivatives/all_derivatives.csv  (combined)
"""

import os
import sys
import csv
import random
import itertools
import argparse
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors, Descriptors, Crippen

# molzip emits "not removing hydrogen atom with dummy atom neighbors" and
# "Incomplete atom labelling" for every fragment join involving an [*:N][H]
# cap. These are expected and harmless; the resulting molecule is still
# sanitised and validated below, so the chatter is suppressed to keep the
# run log readable. Any genuinely invalid build is counted as `invalid`.
RDLogger.DisableLog("rdApp.warning")
RDLogger.DisableLog("rdApp.error")

sys.path.insert(0, os.path.dirname(__file__))
from common import load_config, ensure_dir, build_derivative


def main(config_path):
    cfg = load_config(config_path)
    out_dir = ensure_dir(os.path.join(cfg["output_dir"], "step2_derivatives"))

    max_derivs = cfg.get("max_derivatives_per_target", None)
    seed = cfg.get("random_seed", 42)
    fragments_cfg = cfg["fragments"]  # {site: [{name, smiles}, ...]}

    # How to name each derivative.
    #   False (default) -- "<target>_D0001", stable and short.
    #   True            -- "<target>_<site1_fragment>_<site2_fragment>_...",
    #                      which is self-describing and is the convention
    #                      used in the manuscript tables. Requires fragment
    #                      names that are safe in a filename.
    id_from_fragments = bool(cfg.get("derivative_id_from_fragments", False))

    # load_config() has already resolved `targets_from` / `targets_include`
    # if the config uses them, so every step sees the same target list.
    targets = cfg.get("targets", [])
    if not targets:
        raise SystemExit("No targets defined (set 'targets' or 'targets_from').")

    all_rows = []

    for tgt in targets:
        name = tgt["name"]
        core_smiles = tgt["core_smiles"]
        parent_combo = {str(k): v for k, v in tgt["parent_combo"].items()}

        sites = sorted(fragments_cfg.keys(), key=str)
        # build list of (site, [(frag_name, frag_smiles), ...]) for each site
        site_options = []
        for site in sites:
            opts = [(f["name"], f["smiles"]) for f in fragments_cfg[site]]
            site_options.append((site, opts))

        # cartesian product across all sites
        combos = list(itertools.product(*[opts for _, opts in site_options]))
        print(f"\n=== {name}: {len(combos)} total combinations across "
              f"{len(sites)} site(s) ===")

        if max_derivs is not None and len(combos) > max_derivs:
            rng = random.Random(seed)
            combos = rng.sample(combos, max_derivs)
            print(f"  Capped to {max_derivs} via random sample (seed={seed})")

        seen_smiles = set()
        rows = []
        idx = 0
        n_skipped_parent = 0
        n_skipped_dup = 0
        n_skipped_invalid = 0

        for combo in combos:
            # combo is a tuple of (frag_name, frag_smiles) per site, in `sites` order
            site_assignment = {}
            site_fragment_smiles = {}
            is_parent = True
            for (site, _), (frag_name, frag_smiles) in zip(site_options, combo):
                site_assignment[site] = frag_name
                site_fragment_smiles[site] = frag_smiles
                if parent_combo.get(site) != frag_name:
                    is_parent = False

            if is_parent:
                n_skipped_parent += 1
                continue

            try:
                mol = build_derivative(core_smiles, site_fragment_smiles)
            except Exception as e:
                n_skipped_invalid += 1
                continue

            canon = Chem.MolToSmiles(mol)
            if canon in seen_smiles:
                n_skipped_dup += 1
                continue
            seen_smiles.add(canon)

            idx += 1
            if id_from_fragments:
                suffix = "_".join(site_assignment[site] for site, _ in site_options)
                derivative_id = f"{name}_{suffix}"
            else:
                derivative_id = f"{name}_D{idx:04d}"
            row = {
                "derivative_id": derivative_id,
                "target": name,
                "smiles": canon,
                "formula": rdMolDescriptors.CalcMolFormula(mol),
                "MW": round(Descriptors.MolWt(mol), 2),
                "logP": round(Crippen.MolLogP(mol), 2),
                "heavy_atoms": mol.GetNumHeavyAtoms(),
            }
            for site, frag_name in site_assignment.items():
                row[f"site_{site}_fragment"] = frag_name
            rows.append(row)

        print(f"  Generated: {len(rows)}  "
              f"(skipped parent={n_skipped_parent}, dup={n_skipped_dup}, "
              f"invalid={n_skipped_invalid})")

        # write per-target CSV
        if rows:
            target_csv = os.path.join(out_dir, f"{name}_derivatives.csv")
            with open(target_csv, "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=rows[0].keys())
                w.writeheader()
                w.writerows(rows)
            print(f"  Written: {target_csv}")

        all_rows.extend(rows)

    if not all_rows:
        print("\nNo derivatives generated -- check your config.")
        return

    # combined CSV (fill missing site_X_fragment columns with "")
    all_fieldnames = sorted(set(k for r in all_rows for k in r.keys()))
    combined_csv = os.path.join(out_dir, "all_derivatives.csv")
    with open(combined_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=all_fieldnames)
        w.writeheader()
        for r in all_rows:
            w.writerow({k: r.get(k, "") for k in all_fieldnames})

    print(f"\nTotal derivatives: {len(all_rows)}")
    print(f"Combined CSV: {combined_csv}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("config", help="Path to pipeline config YAML")
    args = parser.parse_args()
    main(args.config)
