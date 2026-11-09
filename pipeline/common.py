"""
common.py
=========
Shared utilities used by all pipeline steps:
  - config loading
  - RDKit 3D conformer generation (ETKDG + MMFF)
  - fragment-based molecule construction via molzip
  - USRCAT similarity helpers
"""

import os
import yaml
from rdkit import Chem
from rdkit.Chem import AllChem


def load_config(path):
    """Load a pipeline config.

    If the config sets `targets_from`, the `targets:` list is read from
    that YAML file instead of being written out inline -- this is how a
    second round of derivatisation chains off the Step 2b nitrogen scan,
    which writes a ready-made `variants_as_targets.yaml`. An optional
    `targets_include` list restricts the set to named targets.

    Resolution happens here, rather than in any single step, so that
    every step downstream sees the same `cfg["targets"]`.
    """
    with open(path) as f:
        cfg = yaml.safe_load(f)

    targets_from = cfg.get("targets_from")
    if targets_from:
        if not os.path.exists(targets_from):
            raise SystemExit(
                f"ERROR: targets_from file not found: {targets_from}\n"
                f"       Run the stage that produces it first (for the "
                f"nitrogen scan: --only 2b)."
            )
        with open(targets_from) as f:
            loaded = (yaml.safe_load(f) or {}).get("targets", [])
        if not loaded:
            raise SystemExit(
                f"ERROR: no 'targets:' found in {targets_from}")

        include = cfg.get("targets_include")
        if include:
            available = {t["name"] for t in loaded}
            missing = [n for n in include if n not in available]
            if missing:
                raise SystemExit(
                    "ERROR: targets_include names not present in "
                    f"{targets_from}:\n"
                    + "".join(f"         {n}\n" for n in missing)
                    + "       Available:\n"
                    + "".join(f"         {n}\n" for n in sorted(available))
                )
            loaded = [t for t in loaded if t["name"] in include]

        if cfg.get("targets"):
            raise SystemExit(
                "ERROR: config sets both 'targets' and 'targets_from'. "
                "Use one or the other.")
        cfg["targets"] = loaded
        print(f"targets_from {targets_from}: {len(loaded)} target(s) loaded")

    return cfg


def ensure_dir(path):
    os.makedirs(path, exist_ok=True)
    return path


def embed_and_optimize(smiles, num_confs=10, seed=42, max_iters=1000):
    """
    Generate `num_confs` ETKDGv3 conformers, MMFF-optimize each, and
    return the molecule containing only the lowest-energy conformer
    plus its MMFF energy. Returns (mol_with_Hs, energy) or (None, None)
    on failure.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, None

    mol = Chem.AddHs(mol)

    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.numThreads = 0

    conf_ids = AllChem.EmbedMultipleConfs(mol, numConfs=num_confs, params=params)
    if len(conf_ids) == 0:
        return None, None

    energies = []
    for cid in conf_ids:
        try:
            ff = AllChem.MMFFGetMoleculeForceField(
                mol, AllChem.MMFFGetMoleculeProperties(mol), confId=cid
            )
            ff.Minimize(maxIts=max_iters)
            energies.append((ff.CalcEnergy(), cid))
        except Exception:
            continue

    if not energies:
        return None, None

    energies.sort(key=lambda x: x[0])
    best_energy, best_cid = energies[0]

    best_mol = Chem.Mol(mol)
    for c in list(best_mol.GetConformers()):
        if c.GetId() != best_cid:
            best_mol.RemoveConformer(c.GetId())

    return best_mol, best_energy


def build_derivative(core_smiles, site_fragment_smiles):
    """
    Build a derivative molecule from a core SMILES containing one or
    more dummy-atom attachment points (e.g. [*:1], [*:2], ...) and a
    dict mapping site number (as string or int) -> fragment SMILES
    (each fragment must contain the matching [*:N] dummy atom).

    Returns a sanitized RDKit Mol, or raises an exception on failure.
    """
    mol = Chem.MolFromSmiles(core_smiles)
    if mol is None:
        raise ValueError(f"Invalid core SMILES: {core_smiles}")

    for site, frag_smiles in site_fragment_smiles.items():
        frag = Chem.MolFromSmiles(frag_smiles)
        if frag is None:
            raise ValueError(f"Invalid fragment SMILES for site {site}: {frag_smiles}")
        combo = Chem.CombineMols(mol, frag)
        mol = Chem.molzip(combo)

    Chem.SanitizeMol(mol)
    return mol


def load_single_mol_sdf(path):
    suppl = Chem.SDMolSupplier(path, removeHs=False)
    mol = next(iter(suppl))
    return mol


def load_multi_mol_sdf(path):
    suppl = Chem.SDMolSupplier(path, removeHs=False)
    return [m for m in suppl if m is not None]
