"""Summarize normalized yields against mapped tail lengths and make the panel plot."""

from __future__ import annotations

import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import spearmanr

CONTROL = "SOX17FNV"
YIELD = "normalized_yield_percent"
LENGTH = "retained_tail_length_aa"


def summarize_panel(normalized: pd.DataFrame, boundaries: pd.DataFrame) -> pd.DataFrame:
    yields = normalized.groupby("variant", as_index=False).agg(
        n_experiments=("biological_replicate", "size"),
        experiment_ids=("biological_replicate", lambda ids: "; ".join(map(str, sorted(ids)))),
        mean_yield_percent=(YIELD, "mean"),
    )
    panel = boundaries.merge(yields, on="variant", how="outer", validate="one_to_one", indicator=True)
    if not panel["_merge"].eq("both").all():
        raise ValueError("The boundary inventory and the yield data contain different constructs.")
    return panel.drop(columns="_merge")


def tail_length_correlations(panel: pd.DataFrame) -> pd.DataFrame:
    intact = panel.loc[panel[LENGTH].notna() & ~panel["n_terminus_deleted"]]
    subsets = {
        "mapped_n_terminus_intact": intact,
        "without_full_length_control": intact.loc[intact["variant"].ne(CONTROL)],
        "primer_mapped_only": intact.loc[intact["boundary_evidence"].eq("primer_mapped")],
    }
    return pd.DataFrame(
        {
            "analysis": name,
            "n_constructs": len(subset),
            "spearman_rho": spearmanr(subset[LENGTH].astype(float), subset["mean_yield_percent"]).statistic,
        }
        for name, subset in subsets.items()
    )


def poster_length_sensitivity(panel: pd.DataFrame, assumed_delta_ta_length: int) -> pd.DataFrame:
    """Recalculate the poster's rank statistics under its ΔTA length assumption."""
    intact = panel.loc[~panel["n_terminus_deleted"]].set_index("variant")
    poster_lengths = intact[LENGTH].copy()
    poster_lengths.loc["SOX17FNV_ΔTA"] = assumed_delta_ta_length
    first = int(poster_lengths.loc["SOX17FNV_ΔTAD"]) + 1
    last = int(poster_lengths.loc["SOX17FNV_ΔC3"]) - 1
    records = []
    for assumed_delta_c3_star_length in [None, *range(first, last + 1)]:
        lengths = poster_lengths.copy()
        lengths.loc["SOX17FNV_ΔC3*"] = assumed_delta_c3_star_length
        lengths = lengths.dropna()
        rho = spearmanr(lengths.astype(float), intact.loc[lengths.index, "mean_yield_percent"]).statistic
        records.append(
            {
                "assumed_delta_ta_tail_aa": assumed_delta_ta_length,
                "assumed_delta_c3_star_tail_aa": assumed_delta_c3_star_length,
                "n_constructs": len(lengths),
                "spearman_rho": rho,
            }
        )
    results = pd.DataFrame(records)
    results["assumed_delta_c3_star_tail_aa"] = results["assumed_delta_c3_star_tail_aa"].astype("Int64")
    return results


def n_terminal_comparisons(normalized: pd.DataFrame) -> pd.DataFrame:
    yields = normalized.pivot(index="biological_replicate", columns="variant", values=YIELD)
    groups = []
    for deletion, intact in [("SOX17FNV_ΔN", CONTROL), ("miniSOX", "SOX17FNV_ΔC1ΔC3")]:
        pair = yields[[deletion, intact]].dropna().rename(
            columns={deletion: "n_deleted_yield_percent", intact: "n_intact_yield_percent"}
        )
        pair = pair.rename_axis(columns=None).reset_index()
        pair.insert(0, "n_deleted_variant", deletion)
        pair.insert(1, "n_intact_variant", intact)
        pair["n_deleted_minus_n_intact_pp"] = (
            pair["n_deleted_yield_percent"] - pair["n_intact_yield_percent"]
        )
        groups.append(pair)
    return pd.concat(groups, ignore_index=True)


def panel_figure(normalized: pd.DataFrame, panel: pd.DataFrame):
    mapped = panel.loc[panel[LENGTH].notna()]
    unresolved = panel.loc[panel[LENGTH].isna()]
    fig, (ax, missing) = plt.subplots(
        1, 2, figsize=(9.5, 5.2), sharey=True, width_ratios=(3.5, 1),
        layout="constrained",
    )
    navy, purple = "#225b7c", "#a44d80"
    for axis in (ax, missing):
        axis.set_axisbelow(True)
        axis.grid(axis="y", color="#e3e8ee", linewidth=0.7)
        axis.axhline(100, color="#687888", linestyle="--", linewidth=0.95)
        axis.spines[["top", "right"]].set_visible(False)
    for n_deleted, group in mapped.groupby("n_terminus_deleted"):
        color, marker = (purple, "s") if n_deleted else (navy, "o")
        values = normalized.merge(group[["variant", LENGTH]], on="variant", validate="many_to_one")
        ax.scatter(values[LENGTH], values[YIELD], s=22, alpha=0.27, color=color, linewidths=0)
        ax.scatter(
            group[LENGTH], group["mean_yield_percent"], s=59, color=color, marker=marker,
            edgecolor="white", linewidth=0.75, label="N-terminal deletion" if n_deleted else "N-terminus intact",
        )
    for variant, label, offset in [
        ("SOX17FNV_ΔC1", "ΔC1", (5, 8)),
        ("SOX17FNV_ΔC2", "ΔC2", (5, -12)),
        ("SOX17FNV_ΔN", "ΔN", (-2, 11)),
        ("miniSOX", "miniSOX", (-21, -18)),
    ]:
        point = mapped.set_index("variant").loc[variant]
        ax.annotate(label, (point[LENGTH], point["mean_yield_percent"]), xytext=offset,
                    textcoords="offset points", fontsize=9, color="#223344")
    for position, row in enumerate(unresolved.itertuples()):
        values = normalized.loc[normalized["variant"].eq(row.variant), YIELD]
        missing.scatter([position] * len(values), values, s=22, color=navy, alpha=0.27, linewidths=0)
        missing.scatter(position, row.mean_yield_percent, s=59, color=navy, edgecolor="white", linewidth=0.75)
    missing.set_xticks(range(len(unresolved)), [name.removeprefix("SOX17FNV_") for name in unresolved["variant"]])
    missing.set_xlim(-0.5, max(0.5, len(unresolved) - 0.5))
    missing.set_xlabel("Tail length unresolved")
    ax.set_ylabel("Normalized colony yield (% of full-length control)")
    ax.set_xlabel("Retained C-terminal length (amino acids)")
    ax.set_xlim(0, 303)
    ax.set_ylim(bottom=-6)
    ax.legend(loc="upper left", frameon=False)
    fig.suptitle("Mouse colony yield across SOX17FNV tail lengths", fontsize=15, fontweight="semibold")
    return fig
