"""
Step 6: Generate one Boltz-2 input YAML per selected derivative (from
Step 5), by taking a user-supplied template YAML and substituting the
ligand SMILES.

The template must contain a placeholder string (default:
"{{LIGAND_SMILES}}") in place of the ligand SMILES value, e.g.:

    version: 1

    sequences:
      - protein:
          id: A
          sequence: GEAPNQALLR...ADEYLIPQQG

      - ligand:
          id: B
          smiles: '{{LIGAND_SMILES}}'

    properties:
      - affinity:
          binder: B

This step does plain text substitution (not YAML re-serialization), so
the rest of the template -- including comments, formatting, and any
other fields -- is preserved exactly.

Optionally, a second placeholder "{{NAME}}" (if present) is replaced
with the derivative_id -- useful for a comment header.

Config keys used (under `boltz2:`):
  template_path     : path to the template YAML (required)
  output_dir        : where to write the generated YAML files
                       (default: <output_dir>/step6_boltz2_yaml)
  input_csv         : CSV with derivative SMILES to use
                       (default: <output_dir>/step5_selection/top_selected_combined.csv)
  smiles_column     : column name containing the SMILES (default: "smiles")
  id_column         : column name containing the derivative ID
                       (default: "derivative_id")
  placeholder       : placeholder string for the SMILES (default: "{{LIGAND_SMILES}}")
  name_placeholder  : placeholder string for the derivative name (default: "{{NAME}}")
"""

import os
import sys
import csv
import argparse

sys.path.insert(0, os.path.dirname(__file__))
from common import load_config, ensure_dir


def main(config_path):
    cfg = load_config(config_path)
    b2 = cfg.get("boltz2")
    if not b2:
        print("ERROR: no 'boltz2:' section found in config.")
        return

    template_path = b2["template_path"]
    output_dir = ensure_dir(
        b2.get("output_dir", os.path.join(cfg["output_dir"], "step6_boltz2_yaml"))
    )
    input_csv = b2.get(
        "input_csv",
        os.path.join(cfg["output_dir"], "step5_selection", "top_selected_combined.csv")
    )
    smiles_col = b2.get("smiles_column", "smiles")
    id_col = b2.get("id_column", "derivative_id")
    placeholder = b2.get("placeholder", "{{LIGAND_SMILES}}")
    name_placeholder = b2.get("name_placeholder", "{{NAME}}")

    if not os.path.exists(template_path):
        print(f"ERROR: template not found: {template_path}")
        return
    if not os.path.exists(input_csv):
        print(f"ERROR: input CSV not found: {input_csv}")
        return

    with open(template_path) as f:
        template = f.read()

    if placeholder not in template:
        print(f"ERROR: placeholder '{placeholder}' not found in "
              f"{template_path}.\n"
              f"       Without it every generated YAML would carry the "
              f"template's own ligand instead of the derivative SMILES.\n"
              f"       Replace the ligand 'smiles:' value in the template "
              f"with {placeholder} and re-run.")
        return

    rows = list(csv.DictReader(open(input_csv)))
    if not rows:
        print(f"No rows found in {input_csv}.")
        return

    n_written = 0
    for r in rows:
        deriv_id = r[id_col]
        smiles = r[smiles_col]

        content = template.replace(placeholder, smiles)
        if name_placeholder in content:
            content = content.replace(name_placeholder, deriv_id)

        out_path = os.path.join(output_dir, f"{deriv_id}.yaml")
        with open(out_path, "w") as f:
            f.write(content)
        n_written += 1

    print(f"Wrote {n_written} Boltz-2 YAML files to {output_dir}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("config", help="Path to pipeline config YAML")
    args = parser.parse_args()
    main(args.config)
