"""Select the mouse Figure 6C panel and compare within-experiment yields."""

from __future__ import annotations

import pandas as pd


def select_figure_6c(
    s6: pd.DataFrame, filters: dict[str, str], variants: list[str]
) -> tuple[pd.DataFrame, int]:
    """Apply the assay filters, then select the control and deletion panel."""
    filter_values = pd.Series(filters)
    mouse_assay = s6.loc[s6[list(filters)].eq(filter_values).all(axis="columns")]
    panel = mouse_assay.loc[mouse_assay["variant"].isin(variants)].copy()
    missing = set(variants) - set(panel["variant"])
    if missing:
        raise ValueError(f"Figure 6C constructs missing from Table S6: {sorted(missing)}")
    return panel, len(mouse_assay)


def normalize_colony_yield(panel: pd.DataFrame, reference: str) -> pd.DataFrame:
    """Average technical repeats, then divide by the control from the same experiment."""
    group_keys = ["biological_replicate", "variant"]
    if panel.duplicated([*group_keys, "technical_replicate"]).any():
        raise ValueError("Duplicate technical replicate IDs within an experiment and construct.")
    if panel["colony_count"].isna().any() or (panel["colony_count"] < 0).any():
        raise ValueError("Colony counts must be present and nonnegative.")

    summaries = panel.groupby(group_keys, as_index=False).agg(
        n_technical_replicates=("colony_count", "size"),
        mean_colony_count=("colony_count", "mean"),
    )
    controls = summaries.loc[summaries["variant"].eq(reference)].drop(columns="variant")
    controls = controls.rename(
        columns={
            "n_technical_replicates": "n_control_technical_replicates",
            "mean_colony_count": "mean_control_colony_count",
        }
    )
    normalized = summaries.merge(
        controls, on="biological_replicate", how="left", validate="many_to_one"
    )
    control_mean = normalized["mean_control_colony_count"]
    invalid = control_mean.isna() | control_mean.le(0)
    if invalid.any():
        experiments = normalized.loc[invalid, "biological_replicate"].unique().tolist()
        raise ValueError(f"Missing or zero full-length control in experiments {experiments}.")

    normalized["normalized_yield_percent"] = 100 * (normalized["mean_colony_count"] / control_mean)
    return normalized


def compare_delta_c1_c2(normalized: pd.DataFrame) -> pd.DataFrame:
    """Pair ΔC1 and ΔC2 only in experiments that measured both variants."""
    labels = {
        "SOX17FNV_ΔC1": "delta_c1_yield_percent",
        "SOX17FNV_ΔC2": "delta_c2_yield_percent",
    }
    yields = normalized.loc[normalized["variant"].isin(labels)].pivot(
        index="biological_replicate", columns="variant", values="normalized_yield_percent"
    )
    matched = yields.reindex(columns=list(labels)).dropna().rename(columns=labels)
    if matched.empty:
        raise ValueError("No experiments contained both ΔC1 and ΔC2.")
    matched["delta_c1_minus_delta_c2_pp"] = (
        matched["delta_c1_yield_percent"] - matched["delta_c2_yield_percent"]
    )
    return matched.rename_axis(columns=None).reset_index()
