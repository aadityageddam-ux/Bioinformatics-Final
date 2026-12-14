# SOX17FNV analysis and figure guide

This reanalysis asks how retained tail length and the region removed relate to
mouse fibroblast colony yield. The endpoint is GFP-positive iPSC colony
formation in the assay reported by [Hu et al. (2023)](https://doi.org/10.1093/nar/gkad597).

## Source data and analysis

The workflow selects 246 colony counts from Supplementary Table S6 after
filtering to mouse iPSCs measured with the same assay and then retaining the
full-length SOX17FNV control and 16 modified constructs in Figure 6C. The
source contains 83 observed experiment-by-construct groups across 11 biological
experiments. Technical counts within each group are averaged and divided by the
mean of its same-experiment full-length control. The resulting percentage is
the unit shown in the matched plots. The tail-length analysis gives each
available experiment equal weight within its construct mean.

Retained length is the number of residues kept from reference positions 139–419.
The [boundary inventory](../results/tail_boundaries.csv) records direct evidence
from Table S1 primers, modeled combinations from Figure 6C, and unresolved
boundaries. The 47- and 73-residue add-backs are inferred by adding the C2
segment, or C2 plus C3, to the 11 residues retained in ΔC. The released main
length analysis uses 13 constructs with intact N-termini and assigned lengths.
Its Spearman correlation is 0.779. The matched data support a descriptive
difference between ΔC1 and ΔC2. The two N-terminal comparisons show both
higher and lower yields across their shared experiments.

## Figures and the tables behind them

| Figure | Source table | How to read it |
|---|---|---|
| [Retained tail length (PDF)](../figures/tail_length_vs_colony_yield.pdf) | [Construct summary](../results/tail_length_panel.csv) and [experiment yields](../results/figure_6c_normalized_yields.csv) | Small points show biological experiments and larger points show construct means. ΔTA and ΔC3* appear in a separate panel because their exact lengths are unresolved. |
| [ΔC1 versus ΔC2 (PDF)](../figures/delta_c1_vs_delta_c2.pdf) | [Matched ΔC1 and ΔC2 results](../results/delta_c1_vs_delta_c2.csv) | Each row contributes one pair of bars for the two 36-residue deletions. The figure shows both experiments that measured both variants. |
| [N-terminal comparisons (PDF)](../figures/n_terminal_comparisons.pdf) | [Matched N-terminal results](../results/n_terminal_comparisons.csv) | Each line connects two constructs with the same tail measured in one experiment. Open markers show an intact N-terminus and filled markers show its deletion. |

Use the [one-command workflow](../README.md#reproducing-this) from the
repository root to regenerate the tables and all figure exports. The same
workflow runs through `make reproduce` when GNU Make is available.

## Earlier poster sensitivity analysis

The [published poster](../poster/sox17fnv-research-day-poster.pdf) reports
Spearman ρ = 0.779 for the 13 constructs in the main analysis. An earlier
draft reported ρ = 0.777 for 14 constructs and assigned ΔTA a retained length
of 275 residues, based on a
proposed deletion at positions 367–372. The available Table S1 primers did
not establish a unique in-frame ΔTA junction on the mouse reference in the
released workflow. The boundary inventory therefore leaves ΔTA unresolved.

Using the earlier draft's 275-residue assumption reproduces ρ = 0.777. With
that assumption held fixed and ΔC3* assigned each integer length between the
mapped ΔTAD and ΔC3 lengths, 229–254 residues, the correlations range from
0.770 to 0.774. These values document the earlier sensitivity analysis.
[Poster sensitivity table](../results/poster_length_sensitivity.csv)

The [research report](../report/sox17fnv-report.md) is available in Markdown
and as a [PDF](../report/sox17fnv-report.pdf).
