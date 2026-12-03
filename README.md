# Comparative genomics: SARS-CoV-2 spike, Egypt vs. a European consensus

Assignment 2 — a comparative study of genomic variation between two geographic regions.

## Submission

**`report.pdf`** is the document to hand in — 14 pages, all figures, both appendices.

| File | What it is |
|---|---|
| [`REPORT.md`](REPORT.md) | the report, rendered inline on GitHub with all eight figures |
| [`docs/report.pdf`](docs/report.pdf) | the same report as a 14-page PDF |
| [`docs/report.docx`](docs/report.docx) | the same report, editable in Word |

`report.pdf` and `report.docx` are also built at the project root with the
student ID filled in; those two are deliberately untracked, so the copies in
`docs/` are the ones in this repository.

Fill in the name / ID / course / instructor row at the top of `REPORT.md`, then
re-run `python scripts/08_build_documents.py` to regenerate the .docx and .pdf.

---

## What this does

Builds a majority-rule **consensus spike (S) sequence from 10 European SARS-CoV-2 genomes**, then
compares **10 Egyptian genomes** against it. Both cohorts come from the same collection window
(1 March – 31 May 2021), so the comparison reflects geography rather than pandemic timing.

| Assignment requirement | Where it is met |
|---|---|
| Consensus sequence built by my own Python script | `msa.majority_consensus` in [`scripts/msa.py`](scripts/msa.py), driven by [`scripts/02_build_consensus.py`](scripts/02_build_consensus.py) |
| Dissimilar regions extracted by my own Python script | `call_aa_variants` + `merge_regions` in [`scripts/04_compare.py`](scripts/04_compare.py) |
| Sequence alignments | `msa.build_msa` — centre-star alignment written for this study |
| Phylogenetic trees | [`scripts/05_phylogenetics.py`](scripts/05_phylogenetics.py) — NJ + UPGMA, 1000 bootstraps |
| Percentage of chemical constituents | `nucleotide_composition` / `aa_composition` in `04_compare.py` |
| Functional interpretation of dissimilar regions | [`scripts/annotation.py`](scripts/annotation.py) — domains, ACE2 contacts, antigenic supersite, cleavage sites |
| The 20 sequences used + the consensus itself | Appendices A and B of the report (generated from the data, so they cannot drift) |

---

## Running it

```bash
python scripts/01_download_sequences.py      # retrieve + verify cohorts from NCBI
python scripts/02_build_consensus.py         # extract S CDS, QC, build the consensus
python scripts/03_fetch_lineages.py          # Pangolin lineages + metadata cross-check
python scripts/04_compare.py                 # alignment, composition, dissimilar regions
python scripts/05_phylogenetics.py           # distances, trees, bootstrap
python scripts/06_figures.py                 # figures
python scripts/07_lineage_concordance.py     # lineage-vs-genotype check
python scripts/08_build_documents.py         # REPORT.md -> report.docx + report.pdf
```

`01_download_sequences.py --survey` reports data availability without downloading anything.

**Requirements:** Python 3 with `biopython`, `numpy`, `scipy`, `matplotlib`.
Document building additionally needs `pypandoc_binary` and `python-docx`; the PDF
step uses Microsoft Word through COM. Without Word the `.docx` is still produced.
Steps 1 and 3 need internet access; everything after runs offline.

No external aligner is required — MAFFT/MUSCLE/Clustal have no build for this platform, so the
multiple alignment is implemented in `scripts/msa.py`.

---

## Layout

```
scripts/
  msa.py                      alignment + consensus engine (written for this study)
  annotation.py               spike domains and functional sites
  01_download_sequences.py    NCBI retrieval with country/date verification
  02_build_consensus.py       CDS extraction, QC, consensus construction
  03_fetch_lineages.py        lineage calls + independent metadata cross-check
  04_compare.py               alignment, composition, variants, dissimilar regions
  05_phylogenetics.py         distance matrix, NJ/UPGMA trees, bootstrap
  06_figures.py               all eight figures
  07_lineage_concordance.py   Alpha-marker concordance check
  08_build_documents.py       REPORT.md -> .docx (pandoc) -> .pdf (Word)
data/
  raw/                        GenBank downloads + candidate metadata
  processed/                  spike CDS FASTAs, the consensus, cohort tables
results/
  tables/                     alignments, composition, variants, regions, distances
  trees/                      Newick trees (incl. bootstrap support) + ASCII tree
  figures/                    fig01–fig08
  summary.json                machine-readable summary
```

---

## Two things worth knowing if you re-run this

**NCBI has no country field.** `Egypt[Country]` is silently rewritten to `Egypt[All Fields]`,
which matches the submitting lab's address — that query returns genomes whose `/country` is
actually South Africa. The scripts use the search only as a wide net and re-check the `/country`
qualifier in Python.

**Shallow screening lies.** The first 300 Egyptian candidates contained **1** genuine Egyptian
genome; screening all 5,517 found **1,107**. The country screen is deliberately exhaustive.
