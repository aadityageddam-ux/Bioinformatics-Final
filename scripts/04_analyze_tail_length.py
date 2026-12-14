#!/usr/bin/env python3
"""Regenerate the tail boundary inventory, panel analysis, and figure exports."""

from __future__ import annotations

import matplotlib
import pandas as pd

matplotlib.use("Agg")

from sox17.comparison_figures import delta_c1_c2_figure, n_terminal_figure
from sox17.paths import DATA_DERIVED, DATA_RAW, FIGURES, RESULTS, ensure_dirs, load_config
from sox17.tail_analysis import (
    n_terminal_comparisons,
    panel_figure,
    poster_length_sensitivity,
    summarize_panel,
    tail_length_correlations,
)
from sox17.tail_boundaries import read_reference_cds, recover_boundaries


def main() -> None:
    config = load_config()
    sources = config["sources"]
    reference = config["tail_reference"]
    cds = read_reference_cds(
        DATA_RAW / f"{sources['sox17_refseq_mrna']}.gb",
        DATA_RAW / f"{sources['sox17_uniprot']}.txt",
        reference["protein_id"],
    )
    if len(cds) // 3 - 1 != config["expected"]["sox17_protein_length"]:
        raise ValueError("Unexpected reference protein length.")
    primers = pd.read_csv(DATA_DERIVED / "s1_primers.csv", keep_default_na=False)
    boundaries = recover_boundaries(cds, primers, reference["tail_start_aa"])
    if boundaries["variant"].tolist() != config["figure_6c_variants"]:
        raise ValueError("The boundary inventory does not match the Figure 6C construct list.")
    normalized = pd.read_csv(RESULTS / "figure_6c_normalized_yields.csv")
    panel = summarize_panel(normalized, boundaries)
    correlations = tail_length_correlations(panel)
    n_terminal = n_terminal_comparisons(normalized)
    outputs = {
        "tail_boundaries.csv": boundaries,
        "tail_length_panel.csv": panel,
        "tail_length_correlations.csv": correlations,
        "n_terminal_comparisons.csv": n_terminal,
        "poster_length_sensitivity.csv": poster_length_sensitivity(
            panel, config["poster_sensitivity"]["assumed_delta_ta_tail_aa"]
        ),
    }
    ensure_dirs()
    for filename, table in outputs.items():
        table.to_csv(RESULTS / filename, index=False, float_format="%.8f", lineterminator="\n")
    matched = pd.read_csv(RESULTS / "delta_c1_vs_delta_c2.csv")
    with matplotlib.rc_context(
        {"svg.hashsalt": "sox17-tail-panel", "svg.fonttype": "none", "pdf.fonttype": 42}
    ):
        panel_plot = panel_figure(normalized, panel)
        panel_plot.savefig(FIGURES / "tail_length_vs_colony_yield.svg", metadata={"Date": None})
        plots = {
            "tail_length_vs_colony_yield.pdf": panel_plot,
            "delta_c1_vs_delta_c2.pdf": delta_c1_c2_figure(matched),
            "n_terminal_comparisons.pdf": n_terminal_figure(n_terminal),
        }
        for filename, figure in plots.items():
            figure.savefig(FIGURES / filename, metadata={"CreationDate": None, "ModDate": None})
    print(correlations.to_string(index=False))


if __name__ == "__main__":
    main()
