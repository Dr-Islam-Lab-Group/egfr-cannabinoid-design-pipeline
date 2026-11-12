#!/usr/bin/env python3
"""
run_pipeline.py
================
Single-command entry point for the full derivative-design pipeline:

  Step 1: 3D conformers for reference molecules + target parents
  Step 2: combinatorial derivative enumeration
  Step 3: 3D conformers for all derivatives
  Step 4: USRCAT similarity scoring vs. references
  Step 5: top-N selection per target
  Step 6: (optional) Boltz-2 YAML generation for selected derivatives

The steps a config needs are chosen from the config itself: a
nitrogen-scan config runs step 2b (and step 6 with --boltz2), a
derivatisation config runs steps 1-5 (1-6 with --boltz2). --only and
--from override that.

Usage
-----
  python run_all.py                                  # everything, one command
  python run_pipeline.py config.yaml                 # one config
  python run_pipeline.py config.yaml --boltz2        # ... and its Boltz-2 inputs
  python run_pipeline.py config.yaml --only 2,3      # run only steps 2 and 3
  python run_pipeline.py config.yaml --from 4        # run steps 4 onward

See README.md for the configuration format.
"""

import os
import sys
import argparse
import importlib

import yaml

PIPELINE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "pipeline")
sys.path.insert(0, PIPELINE_DIR)

STEPS = {
    1: ("step1_reference_conformers", "Reference & parent 3D conformers"),
    2: ("step2_enumerate_derivatives", "Combinatorial derivative enumeration"),
    "2b": ("step2b_nitrogen_scan", "Bioisosteric nitrogen scan (C -> N)"),
    3: ("step3_derivative_conformers", "Derivative 3D conformers"),
    4: ("step4_similarity", "USRCAT similarity scoring"),
    5: ("step5_select_top", "Top-N selection"),
    6: ("step6_generate_boltz2_yaml", "Boltz-2 YAML generation"),
}


def parse_step_list(s):
    """Accepts integers and the string '2b', e.g. '2b' or '2,3' or '2b,3'."""
    out = []
    for tok in s.split(","):
        tok = tok.strip()
        out.append(tok if tok in STEPS and not tok.isdigit() else int(tok))
    return out


def default_steps(config_path, boltz2):
    """Which steps this config needs, read from the config itself."""
    with open(config_path) as fh:
        cfg = yaml.safe_load(fh) or {}

    is_scan = "nitrogen_scan" in cfg
    has_targets = bool(cfg.get("targets") or cfg.get("targets_from"))

    if is_scan and not has_targets:
        # A scan config has no `targets`/`fragments` pairing to enumerate:
        # step 2b builds the scaffold variants, step 6 writes their inputs.
        steps = ["2b"]
        if boltz2:
            steps.append(6)
        return steps

    if not has_targets:
        raise SystemExit(
            f"ERROR: {config_path} has neither `targets`, `targets_from` nor "
            f"`nitrogen_scan`, so there is nothing to build."
        )

    return list(range(1, 7 if boltz2 else 6))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                      formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("config", help="Path to pipeline config YAML")
    parser.add_argument("--boltz2", action="store_true",
                         help="Also run step 6 (Boltz-2 YAML generation)")
    parser.add_argument("--only", type=str, default=None,
                         help="Comma-separated list of step numbers to run, "
                              "e.g. '2,3' (overrides --boltz2 and --from)")
    parser.add_argument("--from", dest="from_step", type=int, default=1,
                         help="Run steps starting from this number (default: 1)")
    args = parser.parse_args()

    if args.only:
        steps_to_run = parse_step_list(args.only)
    else:
        steps_to_run = default_steps(args.config, args.boltz2)
        if args.from_step > 1:
            steps_to_run = [s for s in steps_to_run
                            if isinstance(s, str) or s >= args.from_step]

    print("=" * 70)
    print(f"Running pipeline steps: {steps_to_run}")
    print(f"Config: {args.config}")
    print("=" * 70)

    for step_num in steps_to_run:
        if step_num not in STEPS:
            print(f"Unknown step: {step_num}, skipping.")
            continue
        module_name, description = STEPS[step_num]
        print(f"\n{'#' * 70}")
        print(f"# STEP {step_num}: {description}")
        print(f"{'#' * 70}")

        module = importlib.import_module(module_name)
        module.main(args.config)

    print("\n" + "=" * 70)
    print("Pipeline complete.")
    print("=" * 70)


if __name__ == "__main__":
    main()
