#!/usr/bin/env python3
"""Generate the Figure 6C colony-yield summaries and matched comparison."""

from __future__ import annotations

import pandas as pd

from sox17.colony_yield import compare_delta_c1_c2, normalize_colony_yield, select_figure_6c
from sox17.paths import DATA_DERIVED, RESULTS, ensure_dirs, load_config


def main() -> None:
    config = load_config()
    source = DATA_DERIVED / "s6_colony_counts.csv"
    if not source.is_file():
        raise SystemExit(f"Missing {source}. Run `make tables` first.")
    s6 = pd.read_csv(source, keep_default_na=False)
    panel, assay_rows = select_figure_6c(
        s6, config["measurement_filters"], config["figure_6c_variants"]
    )
    observed = {
        "s6_colony_count_rows": len(s6),
        "mouse_assay_rows": assay_rows,
        "figure_6c_colony_count_rows": len(panel),
        "figure_6c_constructs": panel["variant"].nunique(),
        "figure_6c_experiments": panel["biological_replicate"].nunique(),
    }
    for name, actual in observed.items():
        expected = config["expected"][name]
        if actual != expected:
            raise ValueError(f"{name}: expected {expected}, observed {actual}")
        print(f"{name}: {actual}")

    normalized = normalize_colony_yield(panel, config["normalisation"]["reference_construct"])
    matched = compare_delta_c1_c2(normalized)
    ensure_dirs()
    normalized_path = RESULTS / "figure_6c_normalized_yields.csv"
    matched_path = RESULTS / "delta_c1_vs_delta_c2.csv"
    normalized.to_csv(normalized_path, index=False, float_format="%.8f", lineterminator="\n")
    matched.to_csv(matched_path, index=False, float_format="%.8f", lineterminator="\n")
    print(f"Wrote {len(normalized)} experiment-by-construct summaries to {normalized_path}")
    print(f"Wrote {len(matched)} matched experiment comparisons to {matched_path}")


if __name__ == "__main__":
    main()
