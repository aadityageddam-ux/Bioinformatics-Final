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

The published colony counts support a within-experiment comparison of
constructs that removed different regions. The released analysis reproduces
that preliminary comparison. The full-panel relationship between retained
tail length and colony yield, and five secondary sequence-property checks,
are planned follow-up analyses.

## Why the primers matter

The paper never prints residue numbers for its deletion constructs. The only
published record of where each construct begins and ends is the set of cloning
primers in Supplementary Table S1. So the first real piece of work is recovering
those boundaries from the primer sequences, cross-checking them against UniProt
annotation that was not used to derive them, and publishing the result as an
auditable table. That table does not exist anywhere in the source paper, and
every downstream number depends on it being right.

## Reproducing this

```bash
git clone https://github.com/aadityageddam-ux/Bioinformatics-Final
cd Bioinformatics-Final
make reproduce
```

`make reproduce` installs the pinned environment with
[uv](https://docs.astral.sh/uv/), downloads every input from its public source,
extracts the published tables, generates the colony-yield outputs below, and
runs the test suite.

Use CPython 3.13, uv, GNU Make, and an internet connection to the public
data sources on the first run. If uv cannot validate the package registry on
Windows, try setting `UV_NATIVE_TLS=true` to use the system trust store.
Without Make, run:

```bash
uv run --locked --extra dev --python 3.13 python scripts/01_fetch_raw.py
uv run --locked --extra dev --python 3.13 python scripts/02_extract_tables.py
uv run --locked --extra dev --python 3.13 python scripts/03_analyze_colony_yield.py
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

## Layout

```
config/analysis.yaml   source metadata, construct labels, and analysis parameters
src/sox17/             the library; every step lives here
scripts/               numbered entry points, run in order
data/raw/              fetched, never edited, never committed
data/derived/          generated
results/               generated colony-yield tables
figures/
tests/
```

## Status

| Phase | What | State |
|---|---|---|
| 0 | Data acquisition, tidy tables | done |
| 1 | Primer to residue boundary recovery, UniProt validation | next |
| 2 | Construct reconstruction, alignment check | |
| 3 | Normalisation and matched ΔC1/ΔC2 comparison | done |
| 4 | The six properties, collinearity matrix | |
| 5 | Correlations, partials, bootstrap, region residuals | |
| 6 | Figures and poster | |

## Generative AI

Developed with Claude (Anthropic), model Opus 5. Scope of use is recorded in
`GAI_ACKNOWLEDGMENT.md` and in commit messages.

## Licence

Code is MIT. The supplementary data belong to Hu *et al.* (2023), published open
access in *Nucleic Acids Research*, and are not redistributed here.
