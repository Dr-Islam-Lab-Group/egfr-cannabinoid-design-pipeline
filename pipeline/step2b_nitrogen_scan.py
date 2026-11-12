"""
Step 2b: Bioisosteric nitrogen scan.

Enumerates scaffold variants in which a single aromatic ring carbon is
replaced by nitrogen (C -> N). This is a minimal, one-atom change that
introduces a hydrogen-bond acceptor at a defined ring position without
altering the overall molecular shape -- used in the manuscript to place
a ring nitrogen within reach of the Met793 backbone NH of EGFR.

Two modes, set per scaffold in the config:

  scan      (default) every aromatic C-H in the scaffold is replaced by
            N in turn. `restrict_smarts` limits the scan to atoms inside
            a matching substructure, e.g. a single ring system.

  explicit  the variant SMILES are listed directly in the config; no
            enumeration is performed. Use this to reproduce a specific
            published set.

Attachment-point dummy atoms ([*:1], [*:2], ...) in `core_smiles` are
carried through unchanged, so the variants produced here can be fed
straight back into Step 2 as new targets for a second round of
fragment substitution.

Output: <output_dir>/step2b_nitrogen_scan/<scaffold>_variants.csv
        <output_dir>/step2b_nitrogen_scan/all_variants.csv
        <output_dir>/step2b_nitrogen_scan/variants_as_targets.yaml
        <output_dir>/step2b_nitrogen_scan/variants_for_boltz2.csv
"""

import argparse
import csv
import os
import sys

import yaml
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

sys.path.insert(0, os.path.dirname(__file__))
from common import build_derivative, ensure_dir, load_config


def _candidate_atoms(mol, restrict_smarts=None):
    """Aromatic ring carbons bearing exactly one hydrogen."""
    idxs = [
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetIsAromatic()
        and a.GetSymbol() == "C"
        and a.IsInRing()
        and a.GetTotalNumHs() == 1
    ]
    if restrict_smarts:
        patt = Chem.MolFromSmarts(restrict_smarts)
        if patt is None:
            raise ValueError(f"Invalid restrict_smarts: {restrict_smarts}")
        allowed = set()
        for match in mol.GetSubstructMatches(patt):
            allowed.update(match)
        if not allowed:
            raise ValueError(
                f"restrict_smarts matched nothing: {restrict_smarts}")
        idxs = [i for i in idxs if i in allowed]
    return idxs


def scan_nitrogen_variants(core_smiles, restrict_smarts=None):
    """Return [(atom_idx, canonical_smiles), ...] for every single C -> N
    substitution that yields a valid molecule. Duplicates arising from
    symmetry are collapsed, keeping the lowest atom index."""
    mol = Chem.MolFromSmiles(core_smiles)
    if mol is None:
        raise ValueError(f"Invalid core SMILES: {core_smiles}")

    out, seen = [], set()
    # positions that cannot be aromatised as N are expected and skipped;
    # silence RDKit's kekulisation errors for those attempts
    RDLogger.DisableLog("rdApp.error")
    for idx in _candidate_atoms(mol, restrict_smarts):
        rw = Chem.RWMol(mol)
        atom = rw.GetAtomWithIdx(idx)
        atom.SetAtomicNum(7)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
        try:
            variant = rw.GetMol()
            Chem.SanitizeMol(variant)
        except Exception:
            continue
        canon = Chem.MolToSmiles(variant)
        if canon in seen:
            continue
        seen.add(canon)
        out.append((idx, canon))
    RDLogger.EnableLog("rdApp.error")
    return out


def _strip_dummies(smiles):
    """The variant with every attachment-point dummy capped by hydrogen,
    so molecular properties of the bare scaffold can be reported.

    Dummies are converted to H rather than deleted: deleting them would
    leave an aromatic ring nitrogen with no hydrogen, which fails
    kekulisation."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    edit = Chem.RWMol(mol)
    for atom in edit.GetAtoms():
        if atom.GetAtomicNum() == 0:
            atom.SetAtomicNum(1)
            atom.SetIsotope(0)
            atom.SetAtomMapNum(0)
    try:
        bare = edit.GetMol()
        Chem.SanitizeMol(bare)
        return Chem.RemoveHs(bare)
    except Exception:
        return None


def main(config_path):
    cfg = load_config(config_path)
    scan_cfg = cfg.get("nitrogen_scan")
    if not scan_cfg:
        print("ERROR: no 'nitrogen_scan:' section found in config.")
        return

    out_dir = ensure_dir(os.path.join(cfg["output_dir"], "step2b_nitrogen_scan"))
    all_rows, as_targets, ligands = [], [], []

    # Fragment SMILES by site and name, used to cap the attachment points with
    # the parent substituents. The variants are scaffolds: they still carry
    # [*:1] / [*:2], so they are not themselves submittable to Boltz-2.
    frag_lookup = {
        str(site): {f["name"]: f["smiles"] for f in frags}
        for site, frags in (cfg.get("fragments") or {}).items()
    }

    for sc in scan_cfg.get("scaffolds", []):
        name = sc["name"]
        core = sc["core_smiles"]
        mode = sc.get("mode", "scan")
        parent_combo = sc.get("parent_combo")

        print(f"\n=== {name} ({mode}) ===")

        if mode == "explicit":
            pairs = [(None, v["smiles"]) for v in sc["variants"]]
            labels = [v["name"] for v in sc["variants"]]
        elif mode == "scan":
            pairs = scan_nitrogen_variants(core, sc.get("restrict_smarts"))
            labels = [f"N_at_atom{idx}" for idx, _ in pairs]
        else:
            raise ValueError(f"Unknown mode '{mode}' for scaffold {name}")

        keep = sc.get("include")           # optional whitelist of names
        rows = []
        for (idx, smi), label in zip(pairs, labels):
            if keep and label not in keep:
                continue
            variant_id = f"{name}_{label}"
            bare = _strip_dummies(smi)
            rows.append({
                "variant_id": variant_id,
                "scaffold": name,
                "label": label,
                "substituted_atom_idx": "" if idx is None else idx,
                "core_smiles": smi,
                "formula_core": rdMolDescriptors.CalcMolFormula(bare) if bare else "",
                "MW_core": round(Descriptors.MolWt(bare), 2) if bare else "",
                "logP_core": round(Crippen.MolLogP(bare), 2) if bare else "",
            })
            if parent_combo is not None:
                as_targets.append({
                    "name": variant_id,
                    "core_smiles": smi,
                    "parent_combo": parent_combo,
                })

                if frag_lookup:
                    site_smiles = {}
                    for site, frag_name in parent_combo.items():
                        site_key = str(site)
                        avail = frag_lookup.get(site_key, {})
                        if frag_name not in avail:
                            raise SystemExit(
                                "ERROR: scaffold '{}' has parent_combo site {} = "
                                "'{}', which is not in `fragments`.\nAdd it, or "
                                "remove the `fragments` section to skip building "
                                "the Boltz-2 ligands.\nAvailable at site {}: {}"
                                .format(name, site_key, frag_name, site_key,
                                        ", ".join(sorted(avail)) or "(none)")
                            )
                        site_smiles[site_key] = avail[frag_name]
                    mol = build_derivative(smi, site_smiles)
                    if mol is None:
                        raise SystemExit(
                            f"ERROR: could not build the parent-substituted "
                            f"ligand for {variant_id}."
                        )
                    ligands.append({
                        "derivative_id": variant_id,
                        "smiles": Chem.MolToSmiles(Chem.RemoveHs(mol)),
                        "scaffold": name,
                    })

        print(f"  variants: {len(rows)}")
        for r in rows:
            print(f"    {r['variant_id']:<42} {r['core_smiles']}")

        if rows:
            path = os.path.join(out_dir, f"{name}_variants.csv")
            with open(path, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)
            print(f"  written: {path}")
        all_rows.extend(rows)

    if not all_rows:
        print("\nNo variants generated -- check your config.")
        return

    combined = os.path.join(out_dir, "all_variants.csv")
    with open(combined, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)

    # ready-to-paste `targets:` block for a second-round Step 2 config
    if as_targets:
        tgt_path = os.path.join(out_dir, "variants_as_targets.yaml")
        class _NoAlias(yaml.SafeDumper):
            def ignore_aliases(self, data):   # keep each block self-contained
                return True
        with open(tgt_path, "w") as fh:
            yaml.dump({"targets": as_targets}, fh, Dumper=_NoAlias,
                      sort_keys=False, default_flow_style=False)
        print(f"\nTargets block for round 2: {tgt_path}")

    if ligands:
        lig_path = os.path.join(out_dir, "variants_for_boltz2.csv")
        with open(lig_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(ligands[0].keys()))
            w.writeheader()
            w.writerows(ligands)
        print(f"Boltz-2 ligands ({len(ligands)}): {lig_path}")

    print(f"Total variants: {len(all_rows)}")
    print(f"Combined CSV: {combined}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", help="Path to pipeline config YAML")
    main(parser.parse_args().config)
