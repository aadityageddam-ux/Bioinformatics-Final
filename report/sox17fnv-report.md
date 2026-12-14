# Colony formation during mouse fibroblast reprogramming with SOX17FNV tail deletions

**Aaditya Geddam · PUBH 3201 · George Washington University · December 2026**

## Summary

This project reanalyzed published mouse fibroblast colony counts to ask whether reprogramming yield tracks retained SOX17FNV tail length and whether the region removed also matters. Across 13 constructs with intact N-termini and assigned lengths, longer tails generally coincided with higher yield (Spearman ρ = 0.779). In both experiments that tested the two 36-residue deletions together, ΔC1 produced more colonies than ΔC2. These observations support a descriptive association with tail length and a difference between the two regions within the tested assay.

## Data and methods

The source was Supplementary Table S6 from [Hu et al. (2023)](https://doi.org/10.1093/nar/gkad597). The full table contains 543 measurements. Filtering to the `TAD_efficiency`, `GFP+`, `mono-OKMSOX`, `iPSC`, and mouse (`m`) records gave 384 measurements. Selecting the full-length SOX17FNV control and the 16 modified constructs in Figure 6C left 246 technical colony counts in 83 experiment-by-construct groups across 11 biological experiments.

The analysis averages technical counts within each construct and experiment, divides by the mean full-length SOX17FNV count from the same experiment, and multiplies by 100. The length analysis used one mean yield per construct, weighting its available biological experiments equally. Matched comparisons used only experiments that measured both members of a pair.

The reference tail was defined as positions 139–419 of mouse SOX17 (RefSeq NP_035571.1 and UniProt Q61473). The workflow validates the translated RefSeq coding sequence against UniProt. It uses Supplementary Table S1 primer matches to locate qualifying junctions and combines mapped regions where Figure 6C specifies a composite deletion or add-back. The boundary table distinguishes these two evidence levels. It leaves the exact ΔTA and ΔC3* boundaries unresolved. ΔN and miniSOX are shown separately because they remove the N-terminus.

## Results

| Experiment | ΔC1 yield | ΔC2 yield | Difference |
|---|---:|---:|---:|
| 9 | 111.1% | 25.6% | 85.5 percentage points |
| 10 | 100.0% | 13.0% | 87.0 percentage points |

**Equal-length deletions.** ΔC1 removes residues 322–357 and ΔC2 removes residues 358–393. Each retains 245 tail residues. The percentages are relative to the same-experiment full-length control. [Matched data](../results/delta_c1_vs_delta_c2.csv) · [Figure](../figures/delta_c1_vs_delta_c2.pdf)

**Overall association.** Spearman ρ was 0.779 for the 13 constructs with assigned lengths and intact N-termini, 0.771 after removing the full-length normalization control, and 0.829 for the seven directly primer-mapped deletions with intact N-termini. Constructs of similar length sometimes differed sharply. For example, ΔTAD retained 228 tail residues and averaged 4.2% of control, while ΔC1ΔC3 retained 219 residues and averaged 118.3% across their respective measured experiments. [Construct summary](../results/tail_length_panel.csv) · [Figure](../figures/tail_length_vs_colony_yield.pdf)

**N-terminal comparisons.** ΔN exceeded the full-length control in three of five matched experiments. MiniSOX exceeded ΔC1ΔC3 in one of three. Both paired comparisons showed increases and decreases across experiments. [Matched data](../results/n_terminal_comparisons.csv) · [Figure](../figures/n_terminal_comparisons.pdf)

## Poster analysis and limitations

The [published poster](../poster/sox17fnv-research-day-poster.pdf) uses the main 13-construct analysis. An earlier draft’s 14-construct correlation (ρ = 0.777) can be reproduced by assigning ΔTA a retained tail length of 275 residues. The published primers did not establish a unique in-frame ΔTA junction in this workflow, so the main analysis omits it. With 275 residues assumed for ΔTA, varying the unresolved ΔC3* length from 229 to 254 residues gives ρ = 0.770–0.774. [Boundary evidence](../results/tail_boundaries.csv) · [Poster sensitivity table](../results/poster_length_sensitivity.csv)

Each construct was measured in one to eleven biological experiments. Many constructs share deleted regions and were compared to the same controls. The design supports descriptive comparisons, and the ΔC1/ΔC2 pattern comes from only two shared experiments. The outcome is colony formation in mouse embryonic fibroblasts. Rejuvenation, long-term cell function, and a specific molecular mechanism would require separate measurements.

## Reproduce the analysis

The [repository README](../README.md#reproducing-this) gives the one-command workflow, source accessions, and data checksums. The verified Windows run regenerated all 12 tracked analysis outputs from a fresh checkout and passed all eight tests.

**Primary source.** Hu H, Ho DHH, Tan DS, et al. Evaluation of the determinants for improved pluripotency induction and maintenance by engineered SOX17. *Nucleic Acids Research*. 2023;51(17):8934–8956. [Article and supplementary data](https://doi.org/10.1093/nar/gkad597)
