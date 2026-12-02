#!/usr/bin/env python3
"""
Alignment utilities written for this study.

Why a hand-written aligner
--------------------------
MAFFT / MUSCLE / Clustal are not available on this machine (no Windows builds via
conda-forge/bioconda), so the multiple sequence alignment is built here using a
centre-star strategy:

    1. every sequence is aligned pairwise (global, affine gaps) to a single
       anchor -- the Wuhan-Hu-1 spike CDS;
    2. each pairwise result is projected onto anchor coordinates;
    3. the projections are merged into one column space, widening columns where
       sequences carry insertions relative to the anchor.

This is the same reference-anchored approach used in routine SARS-CoV-2
genomic surveillance. It is well suited here because all sequences are the same
gene from the same virus species (high identity, few indels), and it has a
property a progressive aligner does not: every column maps to a known
Wuhan-Hu-1 coordinate, so variants can be named in standard notation
(e.g. D614G) without any extra coordinate conversion.

Insertions relative to the anchor are preserved, not discarded.
"""

from __future__ import annotations

from Bio.Align import PairwiseAligner
from Bio.Seq import Seq

__all__ = [
    "make_aligner", "project_to_anchor", "build_msa",
    "majority_consensus", "pct_identity", "translate_cds",
    "locate_cds_by_homology",
]

GAP = "-"
AMBIG = set("NnRYKMSWBDHVrykmswbdhv?")


# --------------------------------------------------------------------------- #
# pairwise alignment
# --------------------------------------------------------------------------- #
def make_aligner() -> PairwiseAligner:
    """Global nucleotide aligner with affine gaps and free end gaps.

    End gaps are free because several GenBank genomes are truncated at the
    5'/3' ends; penalising that truncation would drag the whole alignment
    out of frame. The gap-open penalty is deliberately steep relative to the
    mismatch score so that real substitutions are not "explained away" as
    cheap pairs of indels.
    """
    al = PairwiseAligner()
    al.mode = "global"
    al.match_score = 2.0
    al.mismatch_score = -3.0
    al.open_gap_score = -10.0
    al.extend_gap_score = -0.5
    al.end_gap_score = 0.0        # free terminal gaps (truncated genomes)
    return al


def project_to_anchor(anchor: str, query: str,
                      aligner: PairwiseAligner | None = None
                      ) -> tuple[list[str], list[str]]:
    """Align `query` to `anchor` and express the result in anchor coordinates.

    Returns
    -------
    cols : list[str], length == len(anchor)
        cols[i] is the query character aligned to anchor position i, or '-'
        where the query has a deletion.
    ins : list[str], length == len(anchor) + 1
        ins[i] holds query characters inserted immediately *before* anchor
        position i; ins[len(anchor)] holds anything after the last position.
    """
    aligner = aligner or make_aligner()
    alignment = aligner.align(anchor, query)[0]
    a_row, q_row = alignment[0], alignment[1]

    n = len(anchor)
    cols = [GAP] * n
    ins = [""] * (n + 1)

    pos = -1
    for a_ch, q_ch in zip(a_row, q_row):
        if a_ch != GAP:
            pos += 1
            cols[pos] = q_ch
        elif q_ch != GAP:
            ins[pos + 1] += q_ch      # insertion sits before the next anchor base
    return cols, ins


# --------------------------------------------------------------------------- #
# multiple sequence alignment
# --------------------------------------------------------------------------- #
def build_msa(anchor: str, sequences: dict[str, str],
              anchor_name: str = "anchor",
              include_anchor: bool = True,
              ) -> tuple[dict[str, str], list[int | None]]:
    """Centre-star MSA of `sequences` against `anchor`.

    Returns
    -------
    rows : dict[name, aligned_string]   (all values the same length)
    coord : list[int | None]
        For every alignment column, the 1-based anchor coordinate it
        represents, or None if the column exists only to hold an insertion.
    """
    aligner = make_aligner()
    n = len(anchor)

    projected = {name: project_to_anchor(anchor, seq, aligner)
                 for name, seq in sequences.items()}

    # Widen each insertion slot to the longest insertion seen there.
    ins_width = [0] * (n + 1)
    for _, ins in projected.values():
        for i, frag in enumerate(ins):
            ins_width[i] = max(ins_width[i], len(frag))

    def assemble(cols: list[str], ins: list[str]) -> str:
        out: list[str] = []
        for i in range(n):
            if ins_width[i]:
                out.append(ins[i].ljust(ins_width[i], GAP))
            out.append(cols[i])
        if ins_width[n]:
            out.append(ins[n].ljust(ins_width[n], GAP))
        return "".join(out)

    rows: dict[str, str] = {}
    if include_anchor:
        rows[anchor_name] = assemble(list(anchor), [""] * (n + 1))
    for name, (cols, ins) in projected.items():
        rows[name] = assemble(cols, ins)

    coord: list[int | None] = []
    for i in range(n):
        coord.extend([None] * ins_width[i])
        coord.append(i + 1)
    coord.extend([None] * ins_width[n])

    lengths = {len(r) for r in rows.values()}
    assert len(lengths) == 1, f"ragged MSA: {lengths}"
    assert len(coord) == lengths.pop(), "coordinate map length mismatch"
    return rows, coord


# --------------------------------------------------------------------------- #
# consensus
# --------------------------------------------------------------------------- #
def majority_consensus(rows: dict[str, str] | list[str],
                       tie_breaker: str | None = None,
                       ) -> tuple[str, list[dict]]:
    """Majority-rule consensus -- the core requirement of the assignment.

    At every alignment column the most frequent character across all sequences
    wins. Three rules make that well defined:

    * Ambiguity codes (N etc.) never win while any sequence gives a real call
      at that column; a column that is ambiguous in every sequence yields 'N'.
      Without this, one poorly covered genome could inject N into the reference.
    * If a gap is the most frequent character, the column is a true deletion in
      the majority of the cohort, so it contributes nothing to the consensus.
    * Ties are broken deterministically: by `tie_breaker` (normally the anchor
      row) when it is one of the tied characters, otherwise alphabetically.
      This keeps the consensus reproducible across runs.

    Returns the gap-free consensus plus a per-column audit trail.
    """
    seqs = list(rows.values()) if isinstance(rows, dict) else list(rows)
    if not seqs:
        raise ValueError("no sequences supplied")
    width = len(seqs[0])
    if any(len(s) != width for s in seqs):
        raise ValueError("consensus input must be an alignment (equal lengths)")

    consensus: list[str] = []
    audit: list[dict] = []

    for i in range(width):
        column = [s[i] for s in seqs]
        counts: dict[str, int] = {}
        for ch in column:
            key = ch.upper() if ch != GAP else GAP
            counts[key] = counts.get(key, 0) + 1

        real = {c: n for c, n in counts.items() if c not in AMBIG}
        pool = real or counts

        top = max(pool.values())
        tied = sorted(c for c, n in pool.items() if n == top)

        if len(tied) > 1 and tie_breaker and i < len(tie_breaker):
            anchor_ch = tie_breaker[i].upper()
            winner = anchor_ch if anchor_ch in tied else tied[0]
        else:
            winner = tied[0]

        if not real:
            winner = "N"

        if winner != GAP:
            consensus.append(winner)

        audit.append({
            "column": i + 1,
            "winner": winner,
            "support": top,
            "depth": len(column),
            "tied": len(tied) > 1,
            "counts": counts,
        })

    return "".join(consensus), audit


# --------------------------------------------------------------------------- #
# small helpers
# --------------------------------------------------------------------------- #
def locate_cds_by_homology(genome: str, ref_cds: str,
                           seed_len: int = 30, slack: int = 90) -> str | None:
    """Recover a CDS from a genome that carries no usable CDS annotation.

    Several GenBank submissions deposit an unannotated genome (all 5 Polish and
    4 Italian candidates in this study). Discarding them would have left the
    European cohort unbalanced, so the gene is located by homology instead:

      1. the first `seed_len` bases of the reference CDS are searched for
         exactly -- the spike 5' end is strongly conserved, so this normally
         hits immediately and costs nothing;
      2. if the seed is absent (a substitution inside it), fall back to a local
         alignment restricted to a window around the expected position, which
         keeps the dynamic-programming matrix small;
      3. from the start codon, codons are read until the first in-frame stop.

    Returns the CDS including its stop codon, or None if no plausible ORF is found.
    """
    genome = genome.upper()
    ref_cds = ref_cds.upper()
    start = genome.find(ref_cds[:seed_len])

    if start < 0:
        # Window generously around the canonical spike position (~21563).
        lo, hi = 19_000, min(len(genome), 28_000)
        window = genome[lo:hi]
        if len(window) < len(ref_cds) // 2:
            return None
        al = PairwiseAligner()
        al.mode = "local"
        al.match_score = 2.0
        al.mismatch_score = -3.0
        al.open_gap_score = -10.0
        al.extend_gap_score = -0.5
        try:
            alignment = al.align(window, ref_cds)[0]
        except Exception:                             # noqa: BLE001
            return None
        target_blocks = alignment.aligned[0]
        if len(target_blocks) == 0:
            return None
        approx = lo + int(target_blocks[0][0])
        # Snap to the nearest ATG so the CDS stays in frame.
        best = None
        for offset in range(-9, 10):
            pos = approx + offset
            if 0 <= pos < len(genome) - 3 and genome[pos:pos + 3] == "ATG":
                if best is None or abs(offset) < abs(best - approx):
                    best = pos
        if best is None:
            return None
        start = best

    limit = min(len(genome), start + len(ref_cds) + slack)
    for end in range(start + 3, limit + 1, 3):
        if genome[end - 3:end] in ("TAA", "TAG", "TGA"):
            return genome[start:end]
    return None


def pct_identity(a: str, b: str, ignore_ambiguous: bool = True) -> float:
    """Percent identity over columns where both rows have a comparable base."""
    same = total = 0
    for x, y in zip(a, b):
        if x == GAP or y == GAP:
            continue
        if ignore_ambiguous and (x in AMBIG or y in AMBIG):
            continue
        total += 1
        same += x.upper() == y.upper()
    return 100.0 * same / total if total else float("nan")


def translate_cds(nt: str) -> str:
    """Translate a CDS, trimming to a whole number of codons first."""
    clean = nt.replace(GAP, "")
    clean = clean[: len(clean) - len(clean) % 3]
    return str(Seq(clean).translate())
