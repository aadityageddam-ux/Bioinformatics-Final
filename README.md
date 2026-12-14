# Does the SOX17FNV disordered tail act by length, or by sequence?

A reproducible reanalysis of the C-terminal deletion panel published by
Hu *et al.* (2023), *Nucleic Acids Research* **51**, 8934–8956
([10.1093/nar/gkad597](https://doi.org/10.1093/nar/gkad597)).

PUBH 3201, Introduction to Bioinformatics, George Washington University, Fall 2026.
Aaditya Geddam.

## The question

Forcing OCT4, SOX2, KLF4 and MYC into an adult cell reprograms it. SOX2 is the
weak link, and Hu *et al.* engineered a SOX17 variant, SOX17FNV, that
outperforms it. They showed the gain depends on SOX17's intrinsically
disordered C-terminal tail rather than on its DNA-binding domain, then deleted
pieces of that tail and counted the resulting colonies.

What they did not establish is **how** the tail works. Two possibilities.

- **Bulk.** Efficiency tracks how many disordered residues are retained, and it
  does not matter much which ones.
- **Sequence.** Some region does something its length alone cannot explain.

The published colony counts support within-experiment comparisons among
constructs that removed different regions. The analysis also compares
retained tail length with colony yield across the constructs whose lengths
could be assigned from the published evidence.

## Reproducing this

```bash
git clone https://github.com/aadityageddam-ux/Bioinformatics-Final
cd Bioinformatics-Final
make reproduce
```

`make reproduce` installs the pinned environment with
[uv](https://docs.astral.sh/uv/), downloads every input from its public source,
extracts the published tables, generates the analysis outputs and figure, and
runs the test suite.

Use CPython 3.13, uv, GNU Make, and an internet connection to the public
data sources on the first run. If uv cannot validate the package registry on
Windows, try setting `UV_NATIVE_TLS=true` to use the system trust store.
Without Make, run:

```bash
uv run --locked --extra dev --python 3.13 python scripts/01_fetch_raw.py
uv run --locked --extra dev --python 3.13 python scripts/02_extract_tables.py
uv run --locked --extra dev --python 3.13 python scripts/03_analyze_colony_yield.py
uv run --locked --extra dev --python 3.13 python scripts/04_analyze_tail_length.py
uv run --locked --extra dev --python 3.13 python -m pytest -q
```

The checked-in `data/raw/MANIFEST.tsv` records the original SHA-256 digests,
file sizes, source URLs, and retrieval times. Your download writes a separate,
untracked `data/raw/MANIFEST.local.tsv`. The downloader verifies cached files
against the local manifest and reports any hash differences in the reference
records. A different hash warrants checking the affected input before relying
on results. The original manifest points to the Europe PMC wrapper archive.
The workflow now downloads the versioned publisher ZIP from the PubMed
Central Open Access bucket and checks its SHA-256 against the value in
`config/analysis.yaml`. The extraction tests require the supplement archive.

## Data sources

| What | Source | Accession |
|---|---|---|
| Mouse *Sox17* mRNA and protein | NCBI RefSeq | `NM_011441.6` / `NP_035571.1` (419 aa) |
| Mouse *Sox2* mRNA and protein | NCBI RefSeq | `NM_011443.4` / `NP_035573.3` (319 aa) |
| Curated domain boundaries | UniProt | `Q61473`, `P48432` |
| Cloning primers (Table S1) | PubMed Central publisher supplement | `PMC10516664.1` |
| Raw colony counts (Table S6) | PubMed Central publisher supplement | `PMC10516664.1` |

Table S6 holds 543 colony counts across 38 construct labels, annotated by
technical replicate, biological replicate, species, delivery system and
detection method.

## Preliminary colony-yield result

Of 543 colony counts in Supplementary Table S6, 384 match the mouse assay
labels `TAD_efficiency`, `GFP+`, `mono-OKMSOX`, `iPSC`, and `m`. Selecting
the 16 variants shown in Figure 6C and the full-length SOX17FNV control leaves
246 counts from 11 experiments. The exact S6 labels are listed in the
[analysis configuration](config/analysis.yaml). Figure 6D shows the source
study's colony-yield measurements.

Within each experiment, average the technical repeats for each construct,
divide by that experiment's mean full-length SOX17FNV count, and multiply by
100. This gives one normalized yield per construct per biological experiment.
The matched comparison includes only experiments that measured both ΔC1 and ΔC2.

| Experiment | ΔC1 yield | ΔC2 yield | Difference (percentage points) |
|---|---:|---:|---:|
| 9 | 111.1% | 25.6% | 85.5 |
| 10 | 100.0% | 13.0% | 87.0 |

[Matched comparison CSV](results/delta_c1_vs_delta_c2.csv) ·
[All experiment-by-construct yields](results/figure_6c_normalized_yields.csv)

The two matched experiments reproduce the preliminary comparison. The number
of experiments supports a descriptive comparison of these variants.

## Retained-tail-length analysis

The [boundary inventory](results/tail_boundaries.csv) gives one-based,
inclusive coordinates in the mouse reference protein. The code translates
the RefSeq CDS and checks it against the annotated RefSeq protein and UniProt
Q61473. It counts residues 139–419 as the reference tail, using residue 138 as
the end of the NCBI HMG-box annotation. Published primers in Table S1 give
direct evidence for unique codon-aligned junctions and new starts or stops.
For combined deletions and add-backs, Figure 6C specifies the component regions
and the code combines their mapped intervals. These rows are labeled as
inferred from the schematic.

ΔC1 removes 322–357 and ΔC2 removes 358–393, leaving 245 tail residues in each
construct. ΔC3 removes 394–419. Under the reference-tail definition, ΔC retains
residues 139–149 and has 11 tail residues. The inferred full length of miniSOX
is 293 residues, consistent with Figure 6D. ΔTA and ΔC3* have measured colony
yields and unresolved exact boundaries, so the plot shows their yields in a
separate panel. Small points show individual biological experiments, larger
markers show construct means, and the horizontal line marks the full-length
control at 100%.

Each construct contributes one mean across its measured biological
experiments. Spearman's ρ was 0.779 across 13 constructs with assigned lengths
and intact N-termini, including full-length SOX17FNV. It was 0.771 after
removing the full-length normalization control and 0.829 across the seven
primer-mapped deletions with intact N-termini. The construct means can use
different subsets of experiments, with one to eleven observations per
construct. The variants share deleted regions and controls. These are descriptive associations. The matched ΔC1/ΔC2 results
show that constructs of the same length can give substantially different
colony yields.

The N-terminal analysis compares ΔN with full-length SOX17FNV in their five
shared experiments and miniSOX with ΔC1ΔC3 in their three shared experiments.
Each pair retains the same tail. These comparisons are reported per
experiment because the direction and size of the differences vary.

- Retained length versus colony yield ([SVG](figures/tail_length_vs_colony_yield.svg), [PDF](figures/tail_length_vs_colony_yield.pdf))
- [Matched ΔC1 versus ΔC2 figure (PDF)](figures/delta_c1_vs_delta_c2.pdf)
- [Matched N-terminal comparison figure (PDF)](figures/n_terminal_comparisons.pdf)
- [Construct summary with experiment IDs](results/tail_length_panel.csv)
- [Rank correlations and sensitivity analyses](results/tail_length_correlations.csv)
- [N-terminal matched comparisons](results/n_terminal_comparisons.csv)

The five secondary sequence-property analyses and full plasmid sequence
verification remain pending. The [researcher notes](docs/methods-and-results.md)
explain the figure inputs, reproduce the course-poster calculation as a
sensitivity analysis, and record the remaining poster and report work.

## Layout

```
config/analysis.yaml   source metadata, construct labels, and analysis parameters
src/sox17/             the library; every step lives here
scripts/               numbered entry points, run in order
data/raw/              fetched, never edited, never committed
data/derived/          generated
results/               generated analysis and colony-yield tables
figures/               generated analysis figures
tests/
```

## Status

| Phase | What | State |
|---|---|---|
| 0 | Data acquisition, tidy tables | done |
| 1 | Reference tail and deletion boundaries | 15 of 17 lengths assigned |
| 2 | Full plasmid sequence verification | pending |
| 3 | Normalization and matched comparisons | done |
| 4 | Retained tail length versus colony yield | done for the mapped panel |
| 5 | Secondary sequence properties | pending |
| 6 | Final report and poster | pending |

## Generative AI

Developed with Claude (Anthropic), model Opus 5. Scope of use is recorded in
`GAI_ACKNOWLEDGMENT.md` and in commit messages.

## Licence

Code is MIT. The supplementary data belong to Hu *et al.* (2023), published open
access in *Nucleic Acids Research*, and are not redistributed here.
