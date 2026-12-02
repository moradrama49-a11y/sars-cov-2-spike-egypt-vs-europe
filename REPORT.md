# Comparative genomic analysis of the SARS-CoV-2 spike gene: Egyptian cases against a European consensus reference

**Assignment 2 — Comparative study of genomic variation between geographic regions**

| | |
|---|---|
| **Student** | Rama Housam Morad |
| **Student ID** | {{STUDENT_ID}} |
| **Course** | _________________________ |
| **Instructor** | _________________________ |
| **Date** | 3 December 2026 |

---

## 1. Summary

Ten SARS-CoV-2 spike (S) coding sequences from **Europe** were used to build a majority-rule
**consensus reference**, and ten spike sequences from **Egypt** were compared against it. Both
cohorts were collected in the same three-month window (1 March – 31 May 2021) so that the
contrast is geographic rather than a reflection of pandemic timing.

The two regions differ sharply, but **not in the way a naive reading would suggest**. Nucleotide
composition is effectively identical between the regions. What differs is *which lineages were
circulating*: the European cohort is near-clonal Alpha (B.1.1.7, 8/10), while the Egyptian cohort
is a diverse mix dominated by the locally circulating C.36 family. As a result, most of the
"dissimilar regions" are positions where the **Egyptian sequences retain the ancestral Wuhan-Hu-1
residue and the European reference carries the derived Alpha mutation** — including deletions and
substitutions at known antibody-binding and receptor-binding sites.

| Finding | Value |
|---|---|
| Consensus reference | 3,813 nt / 1,270 aa; 99.816% identical to Wuhan-Hu-1 |
| Median identity to consensus — Europe | 99.974% (range 99.764–100.000) |
| Median identity to consensus — Egypt | 99.738% (range 99.607–99.974) |
| Difference in identity | Mann-Whitney U = 87.0, **p = 0.0053** |
| Amino-acid changes vs consensus | Europe 2.5/sequence; **Egypt 11.2/sequence (4.5×)** |
| Distinct amino-acid changes | 28, grouped into **16 dissimilar regions** |
| Nucleotide composition difference | **none significant** (all Holm-adjusted p > 0.05) |

---

## 2. Study design

### 2.1 Choice of disease and gene

**Disease:** COVID-19 (SARS-CoV-2).
**Gene:** the spike (S) coding sequence — 3,822 nt / 1,273 aa in Wuhan-Hu-1.

Spike was chosen because it is the best-functionally-annotated gene in the genome: its domains,
its receptor-binding interface with human ACE2, its antibody-binding supersite and its protease
cleavage sites are all mapped to specific residues. That makes the final required step of the
assignment — interpreting the *function* of the dissimilar regions — something that can be done
against published structural and immunological evidence rather than guessed at.

### 2.2 Cohorts

| | Reference region | Case region |
|---|---|---|
| Region | Europe | Egypt |
| Countries | Austria, Italy, Netherlands, Poland, Spain (2 each) | Egypt |
| n | 10 | 10 |
| Window | 2021-03-01 – 2021-05-31 | 2021-03-01 – 2021-05-31 |
| Lineages | B.1.1.7 ×8, B.1.177 ×1, B.1.258 ×1 | C.36.3 ×3, C.17 ×2, B.1.1.7 ×2, B.1 ×1, B.1.170 ×1, C.36 ×1 |

An **anchor**, Wuhan-Hu-1 (`NC_045512.2`), is used throughout for coordinates and as the tree
outgroup. It is never part of either cohort and never votes in the consensus.

![Study design](results/figures/fig01_cohort_design.png)

**Figure 1.** Study design: lineage composition of the two cohorts (left) and collection dates within the matched window (right).

**Why the window matters.** Without matching collection dates, any comparison of 2021 sequences
measures variant turnover over time as much as geography. Restricting both cohorts to the same
three months removes that confounder. A residual imbalance remains and is stated honestly: the
European samples fall between 1 March and 26 April, whereas the Egyptian samples run to 29 May.

---

## 3. Methods

All analysis code is in `scripts/` and was written for this assignment. The consensus
construction and the dissimilar-region extraction — the two steps the assignment requires to be
coded — are in `scripts/msa.py` and `scripts/04_compare.py` respectively.

### 3.1 Two data-retrieval traps that had to be solved

**Trap 1 — NCBI does not index a country field.** The obvious query `Egypt[Country]` is silently
rewritten by Entrez to `Egypt[All Fields]`, which also matches the *submitting laboratory's
address*. Verified directly:

```
term   : txid2697049[Organism] AND Egypt[Country]
xlat   : txid2697049[Organism] AND Egypt[All Fields]
result : records whose /country qualifier is actually "South Africa"
```

The search is therefore used only as a wide net, and the authoritative `/country` qualifier is
re-checked in Python for every candidate.

**Trap 2 — shallow screening is misleading.** Screening the first 300 Egyptian candidates found
**1** genuine Egyptian genome. Screening all 5,517 found **1,107**. The country filter is
exhaustive for this reason.

Metadata was then independently cross-checked against the NCBI Datasets API (a separate source
from the Entrez qualifiers used to select the cohorts). **All 20 sequences passed** on region,
country and collection date.

### 3.2 Extraction and quality control

The spike CDS was taken from each genome's own `CDS /gene="S"` annotation. Nine European
candidates (all 5 Polish, 4 Italian) were deposited **without annotation**; rather than discard
them and leave the cohort unbalanced, their spike was recovered by homology to the anchor
(`msa.locate_cds_by_homology`). QC then required: length within 60 nt of 3,822; ≤1% ambiguous
bases; an ATG start; a length divisible by three; and no internal stop codons.

**21/25 European and 25/25 Egyptian candidates passed.** The four rejections were all excess
ambiguity (one at 9.19% N). Extra candidates were downloaded precisely so QC failures would not
force a compromise.

### 3.3 Alignment

No MAFFT, MUSCLE or Clustal build is available for this platform, so the multiple alignment is
implemented in `scripts/msa.py` as a **centre-star alignment** anchored on the Wuhan-Hu-1 spike:
each sequence is aligned pairwise (global, affine gaps, free end gaps) to the anchor, each result
is projected onto anchor coordinates, and the projections are merged into one column space that
widens where sequences carry insertions. Insertions are preserved, not discarded.

This is the approach used in routine SARS-CoV-2 surveillance, and it has a property a progressive
aligner does not: **every column maps to a known Wuhan-Hu-1 coordinate**, so variants can be named
in the standard notation (D614G, N501Y) that the functional literature uses. The final alignment
is 22 rows × 3,822 columns with zero insertion columns.

### 3.4 Consensus construction (assignment requirement)

`msa.majority_consensus` takes the most dominant character at each aligned position across the 10
European sequences. Three rules make this well defined:

- **Ambiguity codes never win** while any sequence gives a real call, so one poorly covered genome
  cannot inject an N into the reference. A position ambiguous in all sequences yields N.
- **If a gap is most frequent**, the position is a true deletion in the majority of the cohort and
  contributes nothing to the consensus.
- **Ties break deterministically** (anchor residue first, then alphabetically), so the consensus is
  reproducible. In practice **no position required a tie-break**; 30 of 3,822 columns showed any
  disagreement at all.

**Result:** 3,813 nt → 1,270 aa, translating cleanly with no internal stop codons and a terminal
stop; 99.816% identical to Wuhan-Hu-1. It is 9 nt shorter than Wuhan-Hu-1 because the European
cohort is majority-Alpha and the consensus therefore **carries the ΔH69/V70 and ΔY144 deletions**.
This single fact drives most of what follows.

### 3.5 A naming subtlety that the results depend on

Because the reference is Alpha-dominated, a literal difference from the consensus often looks
backwards. An Egyptian sequence carrying the original Wuhan residue at 501 is reported as
`Y501N` — it differs from the reference, but it is the *reference* that is derived. Every
difference is therefore reported in two ways:

- `label_vs_consensus` — the literal difference from this study's reference (what the assignment asks for);
- `label_vs_wuhan` — standard notation against Wuhan-Hu-1 (what the literature is keyed to);
- `change_class` — which of the two is the derived one: `case_derived`, `case_retains_ancestral`, or `both_derived_differently`.

### 3.6 Phylogenetics and statistics

Uncorrected p-distances with pairwise deletion; neighbour-joining and UPGMA trees rooted on the
Wuhan-Hu-1 outgroup; 1,000 column-resampled bootstrap replicates (seed fixed for
reproducibility). At <0.5% divergence a Jukes-Cantor correction changes distances by far less
than bootstrap resolution, so none is applied. Cohort comparisons use Mann-Whitney U (n = 10 per
group gives no useful normality check) with a Holm correction within each metric family.

> **Bootstrap caveat worth noting:** the replicates must be rooted on the same outgroup as the
> target tree. Biopython scores support by comparing the *sets of leaves* below each node, and
> those sets depend on rooting — comparing a rooted tree against unrooted replicates collapsed
> support on the main Alpha clade from 95.6% to 0.1%.

---

## 4. Results

### 4.1 Chemical composition

![Nucleotide composition](results/figures/fig02_nt_composition.png)

**Figure 2.** Nucleotide composition of the spike CDS. Points are individual sequences; no metric differs significantly between cohorts after Holm correction.

Nucleotide composition is **indistinguishable between the regions**. Medians: A 29.4%, C 18.9%,
G 18.4%, T 33.3%; GC 37.3%; GC3 26.7%. **No nucleotide metric is significant** after Holm
correction (all p > 0.05). The strong AT bias and the low third-position GC are characteristic of
coronaviruses generally, not of either region.

![Amino-acid composition](results/figures/fig03_aa_composition.png)

**Figure 3.** Amino-acid composition, Egypt minus Europe. Every difference is smaller than 1.3 residues per 1,273-residue protein.

Amino-acid composition yields 11 metrics with Holm-adjusted p < 0.05 — and this is a **statistical
trap that must not be over-read**. The effect sizes are minute:

| Metric | Europe | Egypt | Difference | ≈ residues per protein |
|---|---|---|---|---|
| pct_M | 1.1024 | 1.0998 | −0.0026 pp | 0.03 |
| pct_C | 3.1496 | 3.1422 | −0.0074 pp | 0.09 |
| pct_Q | 4.8819 | 4.8704 | −0.0115 pp | 0.15 |
| pct_S | 7.7165 | 7.8162 | +0.0996 pp | 1.27 |

**Eight of the eleven "significant" differences correspond to less than one residue in a
1,273-residue protein.** They clear the threshold only because the European cohort is near-clonal
(8/10 identical-lineage), giving it almost zero within-group variance. The honest conclusion is
that **composition does not meaningfully differ**; the few genuine shifts are simply the
arithmetic consequence of the handful of lineage-defining substitutions and the 3-residue deletion.

### 4.2 Divergence from the consensus reference

![Identity to consensus](results/figures/fig04_identity.png)

**Figure 4.** Nucleotide identity to the European consensus; horizontal bars mark cohort medians.

| | Europe | Egypt |
|---|---|---|
| Median identity to consensus | 99.974% | 99.738% |
| Range | 99.764–100.000% | 99.607–99.974% |
| Amino-acid changes per sequence | 2.5 | **11.2** |

Mann-Whitney U = 87.0, **p = 0.0053**. Egyptian sequences are ~4.5× more diverged from the
European reference than European sequences are, which is the expected consequence of building the
reference from one of the two cohorts.

Mean pairwise p-distance: within Europe 0.00129 (≈4.9 nt), within Egypt 0.00191 (≈7.3 nt),
between cohorts 0.00259 (≈9.9 nt). **Egypt is internally more diverse than Europe** — consistent
with a clonal Alpha sweep in Europe against continued co-circulation of several lineages in Egypt.

### 4.3 Dissimilar regions and their functional interpretation

![Variant map](results/figures/fig05_variant_map.png)

**Figure 5.** Spike domain architecture with the per-cohort frequency of each difference. A label reading “no X” means the European reference carries mutation X and the Egyptian sequences do not.

Sixteen dissimilar regions were extracted. The table below gives the ones carried by ≥40% of the
Egyptian cohort. "Direction" states which cohort holds the derived allele.

| Region | Residue(s) | Egypt | Direction | Domain / site | Functional interpretation |
|---|---|---|---|---|---|
| R3 | 69–70 | 100% | Egypt ancestral | NTD, RDR1 | Egyptian sequences **retain H69/V70**; the European reference carries ΔH69/V70, which increases the proportion of cleaved, fusion-competent spike and raises infectivity, and which causes S-gene target failure in some PCR assays. |
| R4 | 144 | 100% | Egypt ancestral | NTD **antigenic supersite** | Egyptian sequences **retain Y144**; the reference's ΔY144 abolishes binding of several NTD-directed neutralising antibodies. |
| R14 | 982 | 100% | Egypt ancestral | HR1 | Lacks the reference's S982A, which alters inter-protomer packing of the trimer. |
| R8 | 501 | 90% | Egypt ancestral | RBD, **direct ACE2 contact** | Lacks N501Y — the substitution that raises ACE2 binding affinity and underpins Alpha's transmissibility. |
| R11 | 716 | 90% | Egypt ancestral | S2 | Lacks T716I. |
| R9 | 570 | 80% | Egypt ancestral | SD1 | Lacks A570D, which shifts the open/closed spike equilibrium. |
| R15 | 1118 | 80% | Egypt ancestral | connector domain | Lacks D1118H. |
| R10 | 677–684 | 80% | mixed | SD2, **furin S1/S2 cleavage site** | A cluster spanning the cleavage site: most Egyptian sequences lack the reference's P681H, while some carry Q677H or P681R. All three positions modulate furin cleavage efficiency and therefore cell entry. |
| R5 | 152 | 50% | **Egypt derived** | NTD **antigenic supersite** | **W152R** — reduces binding of NTD-directed neutralising antibodies. |
| R6 | 346 | 50% | **Egypt derived** | RBD | **R346S** — a class-3 antibody epitope; associated with reduced neutralisation by some monoclonals. |
| R13 | 899 | 50% | **Egypt derived** | S2 | A899S, a C.36 lineage marker with no established phenotype. |
| R7 | 452 | 40% | **Egypt derived** | RBD, **receptor-binding motif** | **L452R** — increases ACE2 affinity *and* reduces class-2 antibody neutralisation; lineage-defining for Delta. |

![Variant heatmap](results/figures/fig06_variant_heatmap.png)

**Figure 6.** Differences from the consensus, per sequence. Teal marks a retained ancestral residue that the reference has mutated; orange marks a derived change the reference lacks.

The heatmap makes the structure plain: the eight European Alpha genomes are nearly blank (they
*are* the reference), while the Egyptian sequences show a dense block of retained ancestral
residues plus a scatter of genuinely derived, Egypt-specific changes.

**The biologically important point** is that the differences are not randomly distributed across
the protein. They concentrate in the NTD antigenic supersite, the receptor-binding domain, and
the furin cleavage site — the three regions under the strongest immune and entry-related
selection. Both cohorts carry changes at these sites, but *different* ones, and in opposite
directions.

### 4.4 Phylogenetic analysis

![Tree](results/figures/fig07_tree.png)

**Figure 7.** Neighbour-joining tree of the spike CDS, rooted on Wuhan-Hu-1, with bootstrap support ≥70% from 1,000 replicates.

**Neither cohort is monophyletic**, and that is the most informative result in the study:

- A well-supported **Alpha clade (95.6% bootstrap)** contains all 8 European B.1.1.7 sequences,
  the consensus, **and 2 Egyptian sequences** — direct evidence that the lineage dominating Europe
  was also present in Egypt in the same window, rather than the two regions evolving separately.
- A separate **98.8%-supported clade** holds five Egyptian sequences (three C.36.3 and two C.17);
  the single C.36 genome falls just outside it. Within that clade the two C.36.3 samples collected
  on the same day group together at 97.6% support.
- The European B.1.177 and B.1.258 sequences fall outside the Alpha clade, near the Egyptian
  B.1/B.1.170 sequences, close to the root.

![Distance heatmap](results/figures/fig08_distance_heatmap.png)

**Figure 8.** Pairwise p-distances between all 22 aligned spike sequences.

The distance matrix shows the same block structure: a tight Alpha block, a distinct C.36/C.17
block, and divergent singletons.

### 4.5 A caveat that qualifies the headline result

The "Alpha reached Egypt" conclusion rests on two Egyptian sequences, so their lineage labels
were checked against their actual spike genotype (`07_lineage_concordance.py`), scoring each
sequence against the 9 diagnostic Alpha spike markers (D614G excluded as non-diagnostic by 2021):

| Sequence | Cohort | Pangolin | Alpha markers present | Missing |
|---|---|---|---|---|
| 8 European sequences | Europe | B.1.1.7 | **9/9** each | — |
| MZ042989.1 | Egypt | B.1.1.7 | **5/9** | ΔH69, ΔV70, Δ144, S982A |
| OK001905.1 | Egypt | B.1.1.7 | **3/9** | ΔH69, ΔV70, Δ144, N501Y, T716I, S982A |

Neither has ambiguous residues at the missing positions, so the absences are in the deposited
sequence rather than coverage gaps. Pangolin assigns lineages genome-wide, so a discordant spike
genotype is **not** proof of misassignment — recombination or reference-filled assembly gaps would
produce the same pattern, and this cannot be resolved from a consensus sequence alone.

**The honest reading:** MZ042989.1 is a reasonably convincing Alpha spike (it carries N501Y,
A570D, P681H, T716I and D1118H); OK001905.1 is much weaker evidence. The claim that Alpha was
circulating in Egypt in this window is supported, but by **one strong and one doubtful sequence**,
not by two clean ones.

---

## 5. Discussion

The comparison between Egypt and Europe in March–May 2021 is, at root, a comparison between two
**different lineage populations** rather than between two independently diverging versions of the
same virus. Europe was in the middle of a near-clonal Alpha sweep; Egypt still carried a mixture
in which the locally circulating C.36 family was the largest component, with Alpha only beginning
to appear.

This has a consequence worth stating plainly, because it is the main interpretive risk in a study
of this design: **a consensus built from one region is not a neutral reference.** Because the
European consensus inherited Alpha's deletions and substitutions, the dominant signal in the
"dissimilar regions" is the *absence* of Alpha mutations in Egypt — the Egyptian sequences look
"different" largely by being closer to the original Wuhan-Hu-1 sequence. Reporting every
difference against both references is what keeps that from being misread as Egypt-specific
evolution.

The genuinely Egypt-specific changes are fewer but more interesting: W152R in the NTD antigenic
supersite, R346S in the RBD, and L452R in the receptor-binding motif. L452R is notable because it
later became lineage-defining for Delta; finding it at 40% in an Egyptian sample from early 2021
illustrates how the same functionally advantageous substitution recurs independently in unrelated
lineages. That convergence — different lineages, same handful of functional sites — is the clearest
biological signal in the dataset.

### Limitations

1. **Sample size.** 10 sequences per region cannot represent a country's epidemic. Lineage
   proportions here are descriptive of this sample only.
2. **Sampling bias.** GenBank deposition is not random. Exhaustive screening found 1,107 Egyptian
   genomes in total, against which several individual European countries each returned more
   candidates than the screening budget allowed to be read; the Egyptian cohort therefore likely
   reflects a small number of sequencing programmes.
3. **Residual temporal mismatch.** European samples end 26 April; Egyptian samples run to 29 May.
4. **One gene.** Spike is the most informative gene for function, but recombination and lineage
   assignment are genome-wide phenomena; a spike-only tree can mislead (§4.5).
5. **Reference-anchored alignment** can under-represent large insertions relative to the anchor.
   None were present here (zero insertion columns), so this did not bite.
6. **Functional annotations are imported from the literature**, not measured here. They describe
   documented phenotypes of these mutations, not effects demonstrated in this dataset.

---

## 6. Reproducing this analysis

```bash
python scripts/01_download_sequences.py      # retrieve + verify cohorts from NCBI
python scripts/02_build_consensus.py         # extract S CDS, QC, build the consensus
python scripts/03_fetch_lineages.py          # Pangolin lineages + metadata cross-check
python scripts/04_compare.py                 # alignment, composition, dissimilar regions
python scripts/05_phylogenetics.py           # distances, NJ/UPGMA trees, bootstrap
python scripts/06_figures.py                 # all figures
python scripts/07_lineage_concordance.py     # Alpha-marker concordance check
```

Requires Python 3 with Biopython, NumPy, SciPy and Matplotlib. Steps 1 and 3 need internet
access; all later steps run offline from the downloaded data.

### Key outputs

| File | Contents |
|---|---|
| `data/processed/consensus_europe_spike.fasta` | **the consensus reference** |
| `results/tables/alignment_nt.fasta` / `alignment_aa.fasta` | 22-sequence alignments |
| `results/tables/dissimilar_regions.csv` | **the 16 dissimilar regions + interpretation** |
| `results/tables/variants_vs_consensus.csv` | every difference, both namings, per sequence |
| `results/tables/variant_frequency.csv` | per-mutation cohort frequencies |
| `results/tables/nucleotide_composition.csv`, `aa_composition.csv` | chemical constituents |
| `results/tables/composition_tests.csv` | tests **with effect sizes** |
| `results/tables/alpha_marker_concordance.csv` | lineage-vs-genotype check |
| `results/trees/nj_tree_support.newick` | NJ tree with bootstrap support |
| `results/summary.json` | machine-readable summary |

---

## 7. References

**Data**
- NCBI Nucleotide / Entrez E-utilities — sequence retrieval. Accessions listed in `data/processed/cohorts_annotated.csv`.
- NCBI Datasets API — Pangolin lineage assignments and independent metadata.
- Wu F. *et al.* (2020) A new coronavirus associated with human respiratory disease in China. *Nature* 579:265–269. [Wuhan-Hu-1, `NC_045512.2`]

**Domain and functional-site definitions**
- UniProt **P0DTC2** — Spike glycoprotein, SARS-CoV-2 (feature table).
- Lan J. *et al.* (2020) Structure of the SARS-CoV-2 spike receptor-binding domain bound to the ACE2 receptor. *Nature* 581:215–220. [ACE2 contact residues]
- McCallum M. *et al.* (2021) N-terminal domain antigenic mapping reveals a site of vulnerability for SARS-CoV-2. *Cell* 184:2332–2347. [NTD antigenic supersite]
- McCarthy K.R. *et al.* (2021) Recurrent deletions in the SARS-CoV-2 spike glycoprotein drive antibody escape. *Science* 371:1139–1142. [recurrent deletion regions]
- Hoffmann M. *et al.* (2020) A multibasic cleavage site in the spike protein of SARS-CoV-2 is essential for infection of human lung cells. *Molecular Cell* 78:779–784. [furin S1/S2 site]

**Lineage background**
- Roshdy W.H. *et al.* (2022) SARS-CoV-2 genetic diversity and lineage dynamics in Egypt. *Viruses* 14(9):1878. <https://pmc.ncbi.nlm.nih.gov/articles/PMC9502207> [C.36 circulation in Egypt and its sub-lineages]

**Software**
- Cock P.J.A. *et al.* (2009) Biopython. *Bioinformatics* 25:1422–1423.
- Harris C.R. *et al.* (2020) Array programming with NumPy. *Nature* 585:357–362.
- Virtanen P. *et al.* (2020) SciPy 1.0. *Nature Methods* 17:261–272.
- Hunter J.D. (2007) Matplotlib. *Computing in Science & Engineering* 9:90–95.

<!-- appendix:start (generated by 08_build_documents.py) -->

---

## Appendix A — Sequences used

**Europe (reference) — n = 10**

| Accession | Country | Collection date | Lineage | CDS (nt) | S CDS from |
|---|---|---|---|---|---|
| `MW723194.1` | Austria | 2021-03-01 | B.1.1.7 | 3813 | submitter annotation |
| `MW913390.1` | Austria | 2021-03-20 | B.1.1.7 | 3813 | submitter annotation |
| `OU470890.1` | Italy | 2021-03-03 | B.1.1.7 | 3813 | homology to anchor |
| `OU470783.1` | Italy | 2021-03-18 | B.1.1.7 | 3813 | homology to anchor |
| `OK356627.1` | Netherlands | 2021-03-13 | B.1.1.7 | 3813 | submitter annotation |
| `OK356625.1` | Netherlands | 2021-04-04 | B.1.1.7 | 3813 | submitter annotation |
| `OU026742.1` | Poland | 2021-03-01 | B.1.258 | 3816 | homology to anchor |
| `OU320206.1` | Poland | 2021-04-08 | B.1.1.7 | 3813 | homology to anchor |
| `PZ765895.1` | Spain | 2021-03-03 | B.1.177 | 3822 | submitter annotation |
| `MZ914594.1` | Spain | 2021-03-24 | B.1.1.7 | 3813 | submitter annotation |

**Egypt (case) — n = 10**

| Accession | Country | Collection date | Lineage | CDS (nt) | S CDS from |
|---|---|---|---|---|---|
| `MW828620.1` | Egypt | 2021-03-01 | B.1 | 3822 | submitter annotation |
| `MZ382832.1` | Egypt | 2021-03-10 | C.36.3 | 3822 | submitter annotation |
| `MW831583.1` | Egypt | 2021-03-22 | C.36 | 3822 | submitter annotation |
| `MZ042989.1` | Egypt | 2021-04-09 | B.1.1.7 | 3822 | submitter annotation |
| `MZ087794.1` | Egypt | 2021-04-25 | C.36.3 | 3822 | submitter annotation |
| `MZ087819.1` | Egypt | 2021-04-25 | C.36.3 | 3822 | submitter annotation |
| `MZ093207.1` | Egypt | 2021-05-02 | B.1.170 | 3822 | submitter annotation |
| `OK001916.1` | Egypt | 2021-05-08 | C.17 | 3822 | submitter annotation |
| `OK001905.1` | Egypt | 2021-05-16 | B.1.1.7 | 3822 | submitter annotation |
| `OK001935.1` | Egypt | 2021-05-29 | C.17 | 3822 | submitter annotation |

Anchor / outgroup: `NC_045512.2` (Wuhan-Hu-1), 3,822 nt — used for coordinates and tree rooting only; it is not a member of either cohort and does not vote in the consensus.

---

## Appendix B — The consensus reference sequence

Majority-rule consensus of the 10 European spike CDSs: **3,813 nt / 1,270 aa**. Also saved as `data/processed/consensus_europe_spike.fasta`.

```
>consensus_europe_spike_S
ATGTTTGTTTTTCTTGTTTTATTGCCACTAGTCTCTAGTCAGTGTGTTAATCTTACAACC
AGAACTCAATTACCCCCTGCATACACTAATTCTTTCACACGTGGTGTTTATTACCCTGAC
AAAGTTTTCAGATCCTCAGTTTTACATTCAACTCAGGACTTGTTCTTACCTTTCTTTTCC
AATGTTACTTGGTTCCATGCTATCTCTGGGACCAATGGTACTAAGAGGTTTGATAACCCT
GTCCTACCATTTAATGATGGTGTTTATTTTGCTTCCACTGAGAAGTCTAACATAATAAGA
GGCTGGATTTTTGGTACTACTTTAGATTCGAAGACCCAGTCCCTACTTATTGTTAATAAC
GCTACTAATGTTGTTATTAAAGTCTGTGAATTTCAATTTTGTAATGATCCATTTTTGGGT
GTTTACCACAAAAACAACAAAAGTTGGATGGAAAGTGAGTTCAGAGTTTATTCTAGTGCG
AATAATTGCACTTTTGAATATGTCTCTCAGCCTTTTCTTATGGACCTTGAAGGAAAACAG
GGTAATTTCAAAAATCTTAGGGAATTTGTGTTTAAGAATATTGATGGTTATTTTAAAATA
TATTCTAAGCACACGCCTATTAATTTAGTGCGTGATCTCCCTCAGGGTTTTTCGGCTTTA
GAACCATTGGTAGATTTGCCAATAGGTATTAACATCACTAGGTTTCAAACTTTACTTGCT
TTACATAGAAGTTATTTGACTCCTGGTGATTCTTCTTCAGGTTGGACAGCTGGTGCTGCA
GCTTATTATGTGGGTTATCTTCAACCTAGGACTTTTCTATTAAAATATAATGAAAATGGA
ACCATTACAGATGCTGTAGACTGTGCACTTGACCCTCTCTCAGAAACAAAGTGTACGTTG
AAATCCTTCACTGTAGAAAAAGGAATCTATCAAACTTCTAACTTTAGAGTCCAACCAACA
GAATCTATTGTTAGATTTCCTAATATTACAAACTTGTGCCCTTTTGGTGAAGTTTTTAAC
GCCACCAGATTTGCATCTGTTTATGCTTGGAACAGGAAGAGAATCAGCAACTGTGTTGCT
GATTATTCTGTCCTATATAATTCCGCATCATTTTCCACTTTTAAGTGTTATGGAGTGTCT
CCTACTAAATTAAATGATCTCTGCTTTACTAATGTCTATGCAGATTCATTTGTAATTAGA
GGTGATGAAGTCAGACAAATCGCTCCAGGGCAAACTGGAAAGATTGCTGATTATAATTAT
AAATTACCAGATGATTTTACAGGCTGCGTTATAGCTTGGAATTCTAACAATCTTGATTCT
AAGGTTGGTGGTAATTATAATTACCTGTATAGATTGTTTAGGAAGTCTAATCTCAAACCT
TTTGAGAGAGATATTTCAACTGAAATCTATCAGGCCGGTAGCACACCTTGTAATGGTGTT
GAAGGTTTTAATTGTTACTTTCCTTTACAATCATATGGTTTCCAACCCACTTATGGTGTT
GGTTACCAACCATACAGAGTAGTAGTACTTTCTTTTGAACTTCTACATGCACCAGCAACT
GTTTGTGGACCTAAAAAGTCTACTAATTTGGTTAAAAACAAATGTGTCAATTTCAACTTC
AATGGTTTAACAGGCACAGGTGTTCTTACTGAGTCTAACAAAAAGTTTCTGCCTTTCCAA
CAATTTGGCAGAGACATTGATGACACTACTGATGCTGTCCGTGATCCACAGACACTTGAG
ATTCTTGACATTACACCATGTTCTTTTGGTGGTGTCAGTGTTATAACACCAGGAACAAAT
ACTTCTAACCAGGTTGCTGTTCTTTATCAGGGTGTTAACTGCACAGAAGTCCCTGTTGCT
ATTCATGCAGATCAACTTACTCCTACTTGGCGTGTTTATTCTACAGGTTCTAATGTTTTT
CAAACACGTGCAGGCTGTTTAATAGGGGCTGAACATGTCAACAACTCATATGAGTGTGAC
ATACCCATTGGTGCAGGTATATGCGCTAGTTATCAGACTCAGACTAATTCTCATCGGCGG
GCACGTAGTGTAGCTAGTCAATCCATCATTGCCTACACTATGTCACTTGGTGCAGAAAAT
TCAGTTGCTTACTCTAATAACTCTATTGCCATACCCATAAATTTTACTATTAGTGTTACC
ACAGAAATTCTACCAGTGTCTATGACCAAGACATCAGTAGATTGTACAATGTACATTTGT
GGTGATTCAACTGAATGCAGCAATCTTTTGTTGCAATATGGCAGTTTTTGTACACAATTA
AACCGTGCTTTAACTGGAATAGCTGTTGAACAAGACAAAAACACCCAAGAAGTTTTTGCA
CAAGTCAAACAAATTTACAAAACACCACCAATTAAAGATTTTGGTGGTTTTAATTTTTCA
CAAATATTACCAGATCCATCAAAACCAAGCAAGAGGTCATTTATTGAAGATCTACTTTTC
AACAAAGTGACACTTGCAGATGCTGGCTTCATCAAACAATATGGTGATTGCCTTGGTGAT
ATTGCTGCTAGAGACCTCATTTGTGCACAAAAGTTTAACGGCCTTACTGTTTTGCCACCT
TTGCTCACAGATGAAATGATTGCTCAATACACTTCTGCACTGTTAGCGGGTACAATCACT
TCTGGTTGGACCTTTGGTGCAGGTGCTGCATTACAAATACCATTTGCTATGCAAATGGCT
TATAGGTTTAATGGTATTGGAGTTACACAGAATGTTCTCTATGAGAACCAAAAATTGATT
GCCAACCAATTTAATAGTGCTATTGGCAAAATTCAAGACTCACTTTCTTCCACAGCAAGT
GCACTTGGAAAACTTCAAGATGTGGTCAACCAAAATGCACAAGCTTTAAACACGCTTGTT
AAACAACTTAGCTCCAATTTTGGTGCAATTTCAAGTGTTTTAAATGATATCCTTGCACGT
CTTGACAAAGTTGAGGCTGAAGTGCAAATTGATAGGTTGATCACAGGCAGACTTCAAAGT
TTGCAGACATATGTGACTCAACAATTAATTAGAGCTGCAGAAATCAGAGCTTCTGCTAAT
CTTGCTGCTACTAAAATGTCAGAGTGTGTACTTGGACAATCAAAAAGAGTTGATTTTTGT
GGAAAGGGCTATCATCTTATGTCCTTCCCTCAGTCAGCACCTCATGGTGTAGTCTTCTTG
CATGTGACTTATGTCCCTGCACAAGAAAAGAACTTCACAACTGCTCCTGCCATTTGTCAT
GATGGAAAAGCACACTTTCCTCGTGAAGGTGTCTTTGTTTCAAATGGCACACACTGGTTT
GTAACACAAAGGAATTTTTATGAACCACAAATCATTACTACACACAACACATTTGTGTCT
GGTAACTGTGATGTTGTAATAGGAATTGTCAACAACACAGTTTATGATCCTTTGCAACCT
GAATTAGACTCATTCAAGGAGGAGTTAGATAAATATTTTAAGAATCATACATCACCAGAT
GTTGATTTAGGTGACATCTCTGGCATTAATGCTTCAGTTGTAAACATTCAAAAAGAAATT
GACCGCCTCAATGAGGTTGCCAAGAATTTAAATGAATCTCTCATCGATCTCCAAGAACTT
GGAAAGTATGAGCAGTATATAAAATGGCCATGGTACATTTGGCTAGGTTTTATAGCTGGC
TTGATTGCCATAGTAATGGTGACAATTATGCTTTGCTGTATGACCAGTTGCTGTAGTTGT
CTCAAGGGCTGTTGTTCTTGTGGATCCTGCTGCAAATTTGATGAAGACGACTCTGAGCCA
GTGCTCAAAGGAGTCAAATTACATTACACATAA
```

<!-- appendix:end -->
