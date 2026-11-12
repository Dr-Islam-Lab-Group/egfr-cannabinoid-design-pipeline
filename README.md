# Cannabinoid-scaffold EGFR inhibitor design pipeline

A configuration-driven Python pipeline for structure-guided derivative
design. It enumerates derivatives of a scaffold, generates 3D conformers,
ranks them by 3D shape/pharmacophore (USRCAT) similarity to a set of
reference inhibitors, and writes ready-to-run [Boltz-2][boltz2] input files
for binding-affinity prediction.

This is the Supplementary Code for the manuscript on cannabinoid-derived
EGFR inhibitors for triple-negative breast cancer. It exists to reproduce
the compounds reported there, and nothing else: each config emits exactly
the compound set of one manuscript table.

| Stage | Config | Emits | Manuscript |
|---|---|---|---|
| 1 | `configs/01_gen1_peripheral_derivatisation.yaml` | 100 first-generation derivatives | Table 4 |
| 2 | `configs/02_nitrogen_insertion.yaml` | 9 nitrogen-insertion scaffold variants | Table 5, Figure 11 |
| 3a | `configs/03a_gen2_eg018_carbolines.yaml` | 12 second-generation, EG-018 series | Table 6 |
| 3b | `configs/03b_gen2_cid716590_azaindole.yaml` | 35 second-generation, CID 716590 series | Table 6 |

156 designed compounds. With the 5 reference inhibitors and the 2 parent
scaffolds of Table 2, that is the 163 compounds of the manuscript.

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

---

## Reproducing the manuscript

One command runs everything:

```bash
python run_all.py
```

It runs the four configs in dependency order — the nitrogen scan first,
because both Stage 3 configs read their cores from its output — writes the
Boltz-2 inputs for every compound, and finishes by checking what it produced
against the manuscript:

```
Compounds                                  got  want  YAML  reference
---------------------------------------------------------------------
nitrogen-insertion scaffold variants         9     9     9
first-generation derivatives               100   100   100
second-generation, EG-018 series            12    12    12
second-generation, CID 716590 series        35    35    35
---------------------------------------------------------------------
Total designed                             156   156
```

It exits non-zero if any count differs. `--no-boltz2` skips step 6;
`--keep` leaves previous output in place.

To run one stage on its own:

```bash
python run_pipeline.py configs/02_nitrogen_insertion.yaml --boltz2
```

Each stage writes to its own `output_dir`, so the four coexist. The compounds
appear as `step2_derivatives/all_derivatives.csv` (Stage 1 and 3) or
`step2b_nitrogen_scan/variants_for_boltz2.csv` (Stage 2), with SMILES and
properties, and as `step6_boltz2_yaml/` — one Boltz-2 input per compound.

Which steps a config needs is read from the config: a nitrogen-scan config
runs step 2b, a derivatisation config runs steps 1–5, and `--boltz2` adds
step 6 to either. `--only` and `--from` override that.

### How each set is pinned

Stage 1 enumerates 152 derivatives (11 Site A × 7 Site B per scaffold, less
the parent combination) and the manuscript reports the top 50 per scaffold
by USRCAT `sim_max`. The ranking runs on every invocation, but ETKDGv3 does
not produce byte-identical conformers across RDKit releases even at a fixed
seed, so compounds within a few thousandths of the cutoff can swap places on
a different build — about 15 of the 100 move. Enumeration order does *not*
depend on the RDKit build, so the derivative IDs are stable, and
`select_ids` in the config lists the published 100. Delete that key to
select purely by rank on your own build.

Stage 3a lists its 12 compounds as explicit `combinations` rather than
enumerating the 4 × 4 product, because only these 12 were submitted to
Boltz-2 and reported. Stage 2 lists its 9 variants explicitly for the same
reason (`mode: explicit`). Stage 3b needs neither: its full 6 × 6 product
less the parent is exactly the 35 reported.

Compound IDs match the manuscript, with two core abbreviations:

| Config / output name | Manuscript name |
|---|---|
| `EG018_gamma_carboline_…` | `EG018_GC_…` |
| `CID716590_6azaindole_…` | `CID716590_AZ6_…` |

So `EG018_gamma_carboline_acrylamide_H` is `EG018_GC_acrylamide_H` in
Table 6.

### Carboline nomenclature

Names follow the position of the ring nitrogen in the pyridoindole
framework, not the atom index in the scan output:

| Name | Ring system | Position of N |
|---|---|---|
| α-carboline | pyrido[2,3-b]indole | adjacent to the C9a fusion carbon |
| β-carboline | pyrido[3,4-b]indole | |
| γ-carboline | pyrido[4,3-b]indole | |
| δ-carboline | pyrido[3,2-b]indole | adjacent to the indole N9 |

Every variant SMILES in `configs/02_nitrogen_insertion.yaml` was verified by
canonicalisation against the molecule actually submitted to Boltz-2, so the
names in the config, in Table 5 and in Figure 11 all refer to the same
structures.

### Reading Boltz-2 output

Boltz-2 reports `affinity_pred_value` as log₁₀(IC₅₀ in µM). The manuscript
uses the developers' recommended conversions:

```
IC50 (nM)  = 10**y * 1e3
pIC50      = (6 - y) * 1.364          # kcal/mol
```

`affinity_probability_binary` is reported separately as the binding
probability and is not derived from `affinity_pred_value`.

---

## The steps

| Step | Script | Output |
|---|---|---|
| 1 | `step1_reference_conformers.py` | lowest-energy 3D conformer per reference molecule and parent |
| 2 | `step2_enumerate_derivatives.py` | derivative SMILES + properties |
| 2b | `step2b_nitrogen_scan.py` | single C → N scaffold variants, plus the same variants capped with the parent substituents, ready for step 6 |
| 3 | `step3_derivative_conformers.py` | lowest-energy 3D conformer per derivative |
| 4 | `step4_similarity.py` | USRCAT similarity of each derivative to each reference |
| 5 | `step5_select_top.py` | the selected derivatives, plus substituent frequencies |
| 6 | `step6_generate_boltz2_yaml.py` | one Boltz-2 input YAML per selected derivative |

Run a subset with `--only 2` / `--only 3,4,5` / `--only 2b`, or everything
from a given step with `--from 4`. Steps read each other's files from disk,
so a later step can be re-run without repeating conformer generation.

Conformers are generated with ETKDGv3 (`num_confs_*` per molecule), each is
MMFF94-minimised (1000 steps), and the lowest-energy conformer is kept.
Minimisation is of the isolated molecule: derivatives are never minimised in
the presence of the protein, because these geometries exist only to give
USRCAT a reasonable 3D shape to compare. Protein context enters at the
Boltz-2 stage, which predicts the complex directly. `random_seed` makes
conformer generation deterministic for a given RDKit build.

Similarity is USRCAT, which scores 3D shape together with pharmacophoric
atom types. Each derivative gets a score against every reference molecule,
plus `sim_max` and `sim_mean` across the set; selection uses `sim_max`.

---

## Config reference

### Scaffolds (`targets`)

A scaffold is its SMILES with each variable substituent replaced by a
numbered dummy atom, `[*:1]`, `[*:2]`, …:

```yaml
targets:
  - name: EG018
    core_smiles: "O=C(c1ccc([*:2])c2ccccc12)c1ccc2c(c1)c1ccccc1n2[*:1]"
    parent_combo:          # which fragment reproduces the parent molecule
      "1": "pentyl"        #   at each site -- excluded from the derivatives
      "2": "H"
```

`parent_combo` names the fragments that rebuild the unmodified parent. That
parent is built as a reference conformer and excluded from the derivative
set, so its fragments must stay in the library even when no derivative uses
them.

Verify a scaffold before running a whole stage — this should print your
parent molecule's canonical SMILES:

```python
from rdkit import Chem
from pipeline.common import build_derivative
m = build_derivative(
    "O=C(c1ccc([*:2])c2ccccc12)c1ccc2c(c1)c1ccccc1n2[*:1]",
    {"1": "[*:1]CCCCC", "2": "[*:2][H]"},
)
print(Chem.MolToSmiles(Chem.RemoveHs(m)))
```

`Chem.RemoveHs` matters: assembling with `[*:2][H]` leaves an explicit
hydrogen, so the raw output will not compare equal to a canonical SMILES
from PubChem.

### Fragment library (`fragments`)

One list per site number, applied at every scaffold that has the matching
dummy atom. Each fragment SMILES must carry its own `[*:N]`:

```yaml
fragments:
  "1":
    - name: "morph"
      smiles: "[*:1]CCCN1CCOCC1"
```

Fragment names appear in filenames when
`derivative_id_from_fragments: true`, so keep them short and free of spaces
and slashes.

### Choosing which derivatives are emitted

Three keys, in increasing order of specificity:

| Key | Effect |
|---|---|
| `top_n` | keep the N highest `sim_max` derivatives per target |
| `select_ids` | keep exactly these derivative IDs; errors if one is absent |
| `combinations` | enumerate only these fragment pairings in the first place |

```yaml
combinations:
  - {"1": "acrylamide", "2": "H"}
  - {"1": "morph",      "2": "Cl"}
```

`combinations` replaces the full combinatorial product. Use it to pin an
exact compound set; omit it to enumerate everything.

### The nitrogen scan (`nitrogen_scan`)

Step 2b replaces one aromatic ring C–H with N at a time. `mode: explicit`
takes a hand-written list of named variant SMILES and is what the shipped
config uses, so the nine published variants are reproduced under the names
used in the manuscript. Attachment points are preserved, so the output feeds
straight into Stage 3 through `targets_from`.

A variant is a scaffold, not a ligand: it still carries its `[*:1]` and
`[*:2]` attachment points. Step 2b caps them with the `parent_combo`
fragments, so the molecule submitted to Boltz-2 is the aza-core bearing the
unmodified parent substituents — which is what Table 5 reports. Those
fragment SMILES come from the config's `fragments` section; drop that
section to skip building the ligands.

`mode: scan` instead enumerates every position in a ring system selected by
`restrict_smarts`, collapsing symmetry duplicates and skipping positions
that cannot be aromatised as nitrogen. It names its output positionally
(`EG018_carbazole_N_at_atom21`), which says nothing about which heterocycle
you have, so assign chemical names by canonicalising the bare ring system
against a reference before reporting them.

### Chaining stages (`targets_from`)

Stage 3 does not retype the aza-scaffolds. It reads them from the file
Stage 2 wrote, and `targets_include` picks the ones carried forward:

```yaml
targets_from: "pipeline_output_nitrogen_scan/step2b_nitrogen_scan/variants_as_targets.yaml"
targets_include:
  - "EG018_gamma_carboline"     # pyrido[4,3-b]indole -- the Stage 2 lead
```

Omit `targets_include` to carry every variant forward. A name that is not in
the file is an error that names the available alternatives, rather than a
silently empty run. `targets_from` is resolved in
`pipeline.common.load_config`, so every step from 2 onwards sees the same
target list.

### Boltz-2 inputs (`boltz2`)

Step 6 copies `templates/boltz2_egfr_kinase.yaml` once per selected
derivative, substituting the ligand SMILES and the derivative ID. The
template holds the EGFR kinase-domain sequence (UniProt P00533, residues
696–1022) and the 25 ATP-site pocket contacts used in the manuscript, with a
6 Å maximum contact distance. Contacts are numbered within the construct —
add 694 for EGFR numbering, so contact 99 is Met793.

The constraints keep every prediction in the ATP site; they do not supply a
pose. Boltz-2 is a co-folding model and predicts each complex structure from
sequence and SMILES alone, so no derivative inherits its parent's binding
mode.

Substitution is plain text, which preserves comments and formatting. The
step aborts if the placeholder is missing from the template, rather than
writing one identical ligand for every file.

---

## Repository layout

```
run_all.py               reproduce every manuscript compound set, one command
run_pipeline.py          driver for one config: --only / --from / --boltz2
pipeline/
  common.py              config loading, conformer generation, molzip assembly
  step1_reference_conformers.py
  step2_enumerate_derivatives.py
  step2b_nitrogen_scan.py
  step3_derivative_conformers.py
  step4_similarity.py
  step5_select_top.py
  step6_generate_boltz2_yaml.py
configs/                 one config per manuscript compound set
templates/
  boltz2_egfr_kinase.yaml   EGFR kinase domain + ATP-site pocket constraints
requirements.txt
CITATION.cff
LICENSE
```

Output directories (`pipeline_output*/`) are git-ignored.

---

## Citation

If you use this code, please cite the accompanying manuscript (see
`CITATION.cff`), and cite [RDKit][rdkit], [USRCAT][usrcat] and
[Boltz-2][boltz2] for the methods it builds on.

[rdkit]: https://www.rdkit.org/
[usrcat]: https://doi.org/10.1186/1758-2946-4-27

## License

MIT — see `LICENSE`.
