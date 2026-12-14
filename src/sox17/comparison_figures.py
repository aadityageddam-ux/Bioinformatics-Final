"""Produce reusable figures from the matched experiment tables."""

from __future__ import annotations

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D

NAVY = "#225b7c"
ORANGE = "#b74619"
CONTROL_YIELD = 100


def delta_c1_c2_figure(matched: pd.DataFrame):
    """Plot the two equal-length deletions using the published matched table."""
    fig, ax = plt.subplots(figsize=(7.0, 4.25), layout="constrained")
    x = range(len(matched))
    for key, label, color, offset in [
        ("delta_c1_yield_percent", "ΔC1", NAVY, -0.18),
        ("delta_c2_yield_percent", "ΔC2", ORANGE, 0.18),
    ]:
        bars = ax.bar([i + offset for i in x], matched[key], width=0.32, label=label, color=color)
        ax.bar_label(bars, labels=[f"{value:.1f}%" for value in matched[key]], padding=4)
    ax.set_xticks(list(x), [f"Experiment {i}" for i in matched["biological_replicate"]])
    ax.set_ylabel("Colony yield (% of full-length control)")
    ax.set_ylim(0, max(matched["delta_c1_yield_percent"].max(), CONTROL_YIELD) + 25)
    ax.axhline(CONTROL_YIELD, color="#687888", linestyle="--", linewidth=0.9)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#e3e8ee", linewidth=0.7)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper right", frameon=False, ncols=2)
    ax.set_title("Colony yields after equal-length SOX17FNV tail deletions", fontweight="semibold")
    return fig


def n_terminal_figure(matched: pd.DataFrame):
    """Show one paired comparison per shared biological experiment."""
    fig, axes = plt.subplots(1, 2, figsize=(8.5, 4.45), sharex=True)
    fig.subplots_adjust(left=0.10, right=0.98, bottom=0.23, top=0.83, wspace=0.18)
    panels = [
        ("SOX17FNV_ΔN", "Full tail", NAVY),
        ("miniSOX", "Tail without C1 and C3", ORANGE),
    ]
    for ax, (label, title, color) in zip(axes, panels, strict=True):
        experiments = matched.loc[matched["n_deleted_variant"].eq(label)].sort_values("biological_replicate")
        y = list(range(len(experiments)))
        intact = experiments["n_intact_yield_percent"]
        deleted = experiments["n_deleted_yield_percent"]
        ax.hlines(y, intact, deleted, color="#778591", linewidth=1.1)
        ax.scatter(intact, y, s=42, facecolor="white", edgecolor=color, zorder=3)
        ax.scatter(deleted, y, s=42, color=color, edgecolor=color, zorder=3)
        ax.set_yticks(y, experiments["biological_replicate"])
        ax.invert_yaxis()
        ax.axvline(CONTROL_YIELD, color="#687888", linestyle="--", linewidth=0.9)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#e3e8ee", linewidth=0.7)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_title(title, loc="left", fontsize=10)
    axes[0].set_ylabel("Biological experiment")
    axes[0].set_xlim(left=0)
    keys = [
        Line2D([], [], marker="o", linestyle="none", markeredgecolor="#2e3b46", markerfacecolor="white",
               label="N-terminus intact"),
        Line2D([], [], marker="o", linestyle="none", color="#2e3b46", label="N-terminus deleted"),
    ]
    fig.legend(handles=keys, loc="lower center", bbox_to_anchor=(0.5, 0.02), ncols=2, frameon=False)
    fig.supxlabel("Colony yield (% of full-length control)", y=0.115)
    fig.suptitle("Colony yields with and without the SOX17FNV N-terminus", fontweight="semibold")
    return fig
