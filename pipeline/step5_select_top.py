"""
Step 5: For each target, rank derivatives by `sim_max` (USRCAT
similarity to the best-matching reference molecule) and select the
top N, where N = `top_n` in the config.

Output: <output_dir>/step5_selection/top_<target_name>.csv
        <output_dir>/step5_selection/top_selected_combined.csv
        <output_dir>/step5_selection/selection_summary.txt
"""

import os
import sys
import csv
import argparse
from collections import Counter

sys.path.insert(0, os.path.dirname(__file__))
from common import load_config, ensure_dir


def main(config_path):
    cfg = load_config(config_path)
    in_csv = os.path.join(cfg["output_dir"], "step4_similarity",
                           "derivative_similarity_scores.csv")
    out_dir = ensure_dir(os.path.join(cfg["output_dir"], "step5_selection"))

    top_n = cfg.get("top_n", 10)

    # `select_ids` pins the published selection. Ranking by USRCAT similarity
    # depends on the 3D conformers, and ETKDGv3 does not give byte-identical
    # conformers across RDKit releases even at a fixed seed, so compounds close
    # to the top-N cutoff can swap places on a different build. Enumeration
    # order is version-independent, so the derivative IDs are stable; listing
    # them reproduces exactly the set reported in the manuscript. Drop the key
    # to select purely by rank.
    select_ids = cfg.get("select_ids")

    if not os.path.exists(in_csv):
        print(f"ERROR: {in_csv} not found. Run step 4 first.")
        return

    rows = list(csv.DictReader(open(in_csv)))
    if not rows:
        print("No similarity scores found.")
        return

    fieldnames = list(rows[0].keys())
    targets = sorted(set(r["target"] for r in rows))

    combined_top = []
    summary_lines = []

    if select_ids is not None:
        available = {r["derivative_id"] for r in rows}
        missing = [i for i in select_ids if i not in available]
        if missing:
            raise SystemExit(
                "ERROR: select_ids lists {} derivative(s) that this run did not "
                "produce, e.g. {}.\nThe fragment library or target list has "
                "changed, so the IDs no longer line up. Fix the config or drop "
                "select_ids to select by rank.".format(len(missing), ", ".join(missing[:5]))
            )
        wanted = set(select_ids)

    for target in targets:
        subset = [r for r in rows if r["target"] == target]
        subset.sort(key=lambda r: float(r["sim_max"]), reverse=True)
        if select_ids is not None:
            top = [r for r in subset if r["derivative_id"] in wanted]
        else:
            top = subset[:top_n]
        combined_top.extend(top)

        out_path = os.path.join(out_dir, f"top_{target}.csv")
        with open(out_path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames)
            w.writeheader()
            w.writerows(top)

        label = f"{len(top)} selected" if select_ids is not None else f"Top {top_n}"
        summary_lines.append(f"\n=== {label} derivatives of {target} ===")
        site_cols = [c for c in fieldnames if c.startswith("site_")]
        header = f"{'ID':28s} " + " ".join(f"{c:18s}" for c in site_cols) + \
                 f"{'sim_max':>10s} {'sim_mean':>10s} {'best_match':>14s}"
        summary_lines.append(header)
        for r in top:
            line = f"{r['derivative_id']:28s} " + \
                   " ".join(f"{r.get(c,''):18s}" for c in site_cols) + \
                   f"{float(r['sim_max']):10.4f} {float(r['sim_mean']):10.4f} {r['best_match']:>14s}"
            summary_lines.append(line)

        for c in site_cols:
            counts = Counter(r.get(c, "") for r in top)
            summary_lines.append(f"  {c} frequency: {dict(counts)}")

        print(f"{target}: top {len(top)} written to {out_path}")

    combined_path = os.path.join(out_dir, "top_selected_combined.csv")
    with open(combined_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(combined_top)

    summary_path = os.path.join(out_dir, "selection_summary.txt")
    with open(summary_path, "w") as f:
        f.write("\n".join(summary_lines))

    print("\n".join(summary_lines))
    print(f"\nCombined selection ({len(combined_top)} total): {combined_path}")
    print(f"Summary: {summary_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("config", help="Path to pipeline config YAML")
    args = parser.parse_args()
    main(args.config)
