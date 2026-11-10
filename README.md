# Cannabinoid-scaffold EGFR inhibitor design pipeline

A configuration-driven Python pipeline for structure-guided derivative
design. It enumerates derivatives of a scaffold, generates 3D conformers,
ranks them by 3D shape/pharmacophore (USRCAT) similarity to a set of
reference inhibitors, and writes ready-to-run [Boltz-2][boltz2] input files
for binding-affinity prediction.

This is the Supplementary Code for the manuscript on cannabinoid-derived
EGFR inhibitors for triple-negative breast cancer. It reproduces the three
compound-design stages reported there:

| Stage | What it does | Config | Compounds |
|---|---|---|---|
| 1 | Peripheral derivatisation of the two parent scaffolds at two sites each | `configs/01_gen1_peripheral_derivatisation.yaml` | 152 |
| 2 | Bioisosteric core nitrogen insertion (single aromatic C → N) | `configs/02_nitrogen_insertion.yaml` | 9 scaffold variants |
| 3a | Second-generation optimisation, EG-018 carboline cores | `configs/03a_gen2_eg018_carbolines.yaml` | 38 |
| 3b | Second-generation optimisation, CID 716590 azaindole core | `configs/03b_gen2_cid716590_azaindole.yaml` | 35 |

Nothing in the pipeline is specific to EGFR or to cannabinoids. Swap the
scaffolds, fragment library and reference molecules in a config file and it
designs derivatives for any target.

[boltz2]: https://github.com/jwohlwend/boltz

---

## Installation

Requires Python 3.9 or newer.

```bash
git clone https://github.com/Dr-Islam-Lab-Group/egfr-cannabinoid-design-pipeline.git
cd egfr-cannabinoid-design-pipeline
python -m venv .venv && source .venv/bin/activate   # optional
pip install -r requirements.txt
```

The only hard dependency is RDKit (plus PyYAML). Boltz-2 itself is **not**
required: the pipeline writes its input files, it does not run it.

Check the install:

```bash
python -c "from rdkit import Chem; print(Chem.MolToSmiles(Chem.MolFromSmiles('c1ccccc1')))"
```

---

## Quick start

Run the stages in order. The Stage 3 configs read their scaffolds from the
output of Stage 2, so Stage 2 must run first.

```bash
# Stage 1 -- peripheral derivatisation (~2 min)
python run_pipeline.py configs/01_gen1_peripheral_derivatisation.yaml --boltz2

# Stage 2 -- nitrogen scan (seconds; no conformers needed)
python run_pipeline.py configs/02_nitrogen_insertion.yaml --only 2b

# Stage 3 -- second-generation optimisation, one config per series (~1 min each)
python run_pipeline.py configs/03a_gen2_eg018_carbolines.yaml --boltz2
python run_pipeline.py configs/03b_gen2_cid716590_azaindole.yaml --boltz2
```

Each stage writes to its own `output_dir`, so the three can coexist.

### Running single steps

```bash
python run_pipeline.py <config> --only 2       # one step
python run_pipeline.py <config> --only 3,4,5   # a subset
python run_pipeline.py <config> --only 2b      # the nitrogen scan
python run_pipeline.py <config> --from 4       # step 4 onward
```

Steps are independent and read each other's files from disk, so a step can
be re-run after editing a config without repeating the expensive conformer
generation.

---

## The steps

| Step | Script | Output |
|---|---|---|
| 1 | `step1_reference_conformers.py` | lowest-energy 3D conformer per reference molecule |
| 2 | `step2_enumerate_derivatives.py` | combinatorial derivative SMILES + properties |
| 2b | `step2b_nitrogen_scan.py` | single C → N scaffold variants |
| 3 | `step3_derivative_conformers.py` | lowest-energy 3D conformer per derivative |
| 4 | `step4_similarity.py` | USRCAT similarity of each derivative to each reference |
| 5 | `step5_select_top.py` | top-N derivatives per scaffold, plus substituent frequencies |
| 6 | `step6_generate_boltz2_yaml.py` | one Boltz-2 input YAML per selected derivative |

Conformers are generated with ETKDGv3 (`num_confs_*` per molecule), each is
MMFF94-minimised, and the lowest-energy conformer is kept. `random_seed`
makes this deterministic: the same config gives the same output.

Similarity is USRCAT, which scores 3D shape together with pharmacophoric
atom types. Each derivative gets a score against every reference molecule,
plus `sim_max` and `sim_mean` across the set; selection uses `sim_max`.

---

## Writing your own config

Every run is driven by one YAML file. The two things to set up are the
scaffolds and the fragment library.

### Scaffolds (`targets`)

A scaffold is its SMILES with each variable substituent replaced by a
numbered dummy atom, `[*:1]`, `[*:2]`, …:

```yaml
targets:
  - name: EG018_CID118796466
    core_smiles: "O=C(c1ccc([*:2])c2ccccc12)c1ccc2c(c1)c1ccccc1n2[*:1]"
    parent_combo:          # which fragment reproduces the parent molecule
      "1": "pentyl"        #   at each site -- excluded from the derivatives
      "2": "H"
```

`parent_combo` names the fragments that rebuild the unmodified parent, so
the parent is not emitted as one of its own derivatives.

Verify a scaffold before running a whole stage — this should print your
parent molecule's canonical SMILES:

```python
from rdkit import Chem
from pipeline.common import build_derivative
m = build_derivative(
    "O=C(c1ccc([*:2])c2ccccc12)c1ccc2c(c1)c1ccccc1n2[*:1]",
    {"1": "[*:1]CCCCC", "2": "[*:2][H]"},
)
print(Chem.MolToSmiles(m))
```

### Fragment library (`fragments`)

One list per site number, applied at every scaffold that has the matching
dummy atom. Each fragment SMILES must carry its own `[*:N]`:

```yaml
fragments:
  "1":
    - name: "H"
      smiles: "[*:1][H]"
    - name: "morpholinopropyl"
      smiles: "[*:1]CCCN1CCOCC1"
```

The full combinatorial product is enumerated, capped at
`max_derivatives_per_target` (a seeded random sample is taken if the
product is larger).

### The nitrogen scan (`nitrogen_scan`)

Stage 2 replaces one aromatic ring C–H with N at a time. `restrict_smarts`
confines the scan to one ring system, so each scaffold can be scanned ring
by ring:

```yaml
nitrogen_scan:
  scaffolds:
    - name: CID716590_indole
      core_smiles: "...c2ccccc12"
      mode: scan
      restrict_smarts: "c1ccc2[nX3]ccc2c1"   # the indole bicycle only
      parent_combo: {"1": "H", "2": "H"}
```

Positions that cannot be aromatised as nitrogen are skipped, and variants
that are identical by symmetry are collapsed. Attachment points are
preserved, so the output feeds straight back into Step 2.

`mode: explicit` instead takes a hand-written list of variant SMILES. The
shipped Stage 2 config uses this mode, so it reproduces exactly the nine
variants evaluated in the study (three carbolines plus quinoline and
isoquinoline for EG-018; four azaindoles for CID 716590) under the same
names used in the manuscript. A commented block at the end of that file
shows the equivalent `scan` setup for exploring every position.

### Chaining stages (`targets_from`)

Stage 3 does not retype the aza-scaffolds. It reads them from the file
Stage 2 wrote, and `targets_include` picks the ones carried forward:

```yaml
targets_from: "pipeline_output_nitrogen_scan/step2b_nitrogen_scan/variants_as_targets.yaml"
targets_include:
  - "EG018_carbazole_N_at_atom21"   # delta-carboline, pyrido[4,3-b]indole
  - "EG018_carbazole_N_at_atom20"   # gamma-carboline, pyrido[3,2-b]indole
```

Variant names are positional (`..._N_at_atom21`). `all_variants.csv` lists
each one's SMILES, formula and logP, so the ring position can be identified
before selecting. To map a variant onto a named heterocycle, strip the
substituents and compare the bare ring system with a reference SMILES --
`N_at_atom21` is pyrido[4,3-b]indole and `N_at_atom20` is
pyrido[3,2-b]indole, for instance. Omit `targets_include` to carry
every variant forward. A name that is not in the file is an error that
names the available alternatives, rather than a silently empty run.

### Boltz-2 inputs (`boltz2`)

Step 6 copies `templates/boltz2_egfr_kinase.yaml` once per selected
derivative, substituting the ligand SMILES and the derivative ID. The
template holds the EGFR kinase-domain sequence (UniProt P00533, residues
696–1022) and the 25 ATP-site pocket contacts used in the manuscript,
numbered within the construct — add 694 for EGFR numbering, so contact 99
is Met793.

Substitution is plain text, which preserves comments and formatting. The
step aborts if the placeholder is missing from the template, rather than
writing one identical ligand for every file.

---


## Repository layout

```
run_pipeline.py          driver: runs steps in order, --only / --from
pipeline/
  common.py              config loading, conformer generation, molzip assembly
  step1_reference_conformers.py
  step2_enumerate_derivatives.py
  step2b_nitrogen_scan.py
  step3_derivative_conformers.py
  step4_similarity.py
  step5_select_top.py
  step6_generate_boltz2_yaml.py
configs/                 one config per manuscript stage
templates/
  boltz2_egfr_kinase.yaml   EGFR kinase domain + ATP-site pocket constraints
requirements.txt
```

Output directories (`pipeline_output*/`) are git-ignored.

---

## Citation

If you use this code, please cite the accompanying manuscript, and cite
[RDKit][rdkit], [USRCAT][usrcat] and [Boltz-2][boltz2] for the methods it
builds on.

[rdkit]: https://www.rdkit.org/
[usrcat]: https://doi.org/10.1186/1758-2946-4-27
