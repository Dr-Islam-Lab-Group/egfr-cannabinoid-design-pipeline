#!/usr/bin/env python3
"""
run_all.py
==========
Reproduce every compound set in the manuscript with one command:

    python run_all.py

It runs the four configs in dependency order -- the nitrogen scan first,
because both second-generation configs read their cores from its output --
and writes the Boltz-2 inputs for each. At the end it compares what was
produced against the counts reported in the manuscript and exits non-zero
if anything differs.

    python run_all.py --no-boltz2     # skip step 6 everywhere
    python run_all.py --keep          # do not clear previous output first
"""

import argparse
import csv
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

# (config, output_dir, what it emits, expected count, manuscript reference)
STAGES = [
    ("configs/02_nitrogen_insertion.yaml",
     "pipeline_output_nitrogen_scan",
     "nitrogen-insertion scaffold variants", 9, "Table 5"),
    ("configs/01_gen1_peripheral_derivatisation.yaml",
     "pipeline_output",
     "first-generation derivatives", 100, "Table 4"),
    ("configs/03a_gen2_eg018_carbolines.yaml",
     "pipeline_output_gen2_eg018",
     "second-generation, EG-018 series", 12, "Table 6"),
    ("configs/03b_gen2_cid716590_azaindole.yaml",
     "pipeline_output_gen2_cid716590",
     "second-generation, CID 716590 series", 35, "Table 6"),
]


def count_yaml(output_dir):
    d = os.path.join(HERE, output_dir, "step6_boltz2_yaml")
    if not os.path.isdir(d):
        return 0
    return len([f for f in os.listdir(d) if f.endswith(".yaml")])


def count_compounds(output_dir):
    """However the stage produced them, count the compounds it ended with."""
    for rel in ("step5_selection/top_selected_combined.csv",
                "step2b_nitrogen_scan/variants_for_boltz2.csv",
                "step2b_nitrogen_scan/all_variants.csv"):
        path = os.path.join(HERE, output_dir, rel)
        if os.path.exists(path):
            with open(path) as fh:
                return sum(1 for _ in csv.DictReader(fh))
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-boltz2", action="store_true",
                    help="skip Boltz-2 input generation (step 6)")
    ap.add_argument("--keep", action="store_true",
                    help="keep existing output directories instead of clearing them")
    args = ap.parse_args()

    if not args.keep:
        for _, out_dir, _, _, _ in STAGES:
            shutil.rmtree(os.path.join(HERE, out_dir), ignore_errors=True)

    for config, _, label, _, _ in STAGES:
        print("\n" + "=" * 70)
        print(f"  {label}")
        print(f"  {config}")
        print("=" * 70, flush=True)
        cmd = [sys.executable, os.path.join(HERE, "run_pipeline.py"),
               os.path.join(HERE, config)]
        if not args.no_boltz2:
            cmd.append("--boltz2")
        result = subprocess.run(cmd, cwd=HERE)
        if result.returncode != 0:
            sys.exit(f"\nFAILED: {config} exited with {result.returncode}")

    print("\n" + "=" * 70)
    print("  Summary")
    print("=" * 70)
    header = f"{'Compounds':<40} {'got':>5} {'want':>5} {'YAML':>5}  reference"
    print(header)
    print("-" * len(header))

    total, ok = 0, True
    for _, out_dir, label, expected, ref in STAGES:
        got = count_compounds(out_dir)
        yamls = count_yaml(out_dir)
        total += got
        flag = "" if got == expected else "   <-- MISMATCH"
        if got != expected:
            ok = False
        if not args.no_boltz2 and yamls != expected:
            ok = False
            flag = flag or "   <-- MISMATCH (Boltz-2 inputs)"
        print(f"{label:<40} {got:>5} {expected:>5} "
              f"{(yamls if not args.no_boltz2 else '-'):>5}{flag}")

    print("-" * len(header))
    print(f"{'Total designed':<40} {total:>5} {156:>5}")
    print("\nWith the 5 reference inhibitors and 2 parent scaffolds of "
          "Table 2, that is the 163 compounds of the manuscript.")

    if not ok:
        sys.exit("\nSome counts do not match the manuscript -- see MISMATCH above.")
    print("\nAll counts match the manuscript.")


if __name__ == "__main__":
    main()
