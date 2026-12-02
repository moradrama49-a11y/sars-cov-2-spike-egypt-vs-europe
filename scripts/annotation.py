#!/usr/bin/env python3
"""
Functional annotation of the SARS-CoV-2 spike protein.

All residue numbers are 1-based in Wuhan-Hu-1 (NC_045512.2 / UniProt P0DTC2)
numbering, which is the convention used for naming spike variants. Every
dissimilar region found in step 4 is looked up here so that differences are
reported as biology (which domain, which functional site) and not only as
coordinates.

Sources for the boundaries below
--------------------------------
  * UniProt P0DTC2 (Spike glycoprotein, SARS-CoV-2) feature table
  * Lan et al., Nature 581:215-220 (2020)        - RBD/ACE2 contact residues
  * McCallum et al., Cell 184:2332-2347 (2021)   - NTD antigenic supersite
  * McCarthy et al., Science 371:1139-1142 (2021)- NTD recurrent deletion regions
  * Hoffmann et al., Mol Cell 78:779-784 (2020)  - furin S1/S2 cleavage site
"""

from __future__ import annotations

# (start, end, domain) inclusive, Wuhan-Hu-1 residue numbering
DOMAINS: list[tuple[int, int, str]] = [
    (1, 13, "signal peptide"),
    (14, 305, "NTD (N-terminal domain, S1)"),
    (306, 318, "NTD-RBD linker (S1)"),
    (319, 541, "RBD (receptor-binding domain, S1)"),
    (542, 591, "SD1 (subdomain 1, S1)"),
    (592, 685, "SD2 (subdomain 2, S1)"),
    (686, 787, "S2 N-terminal region"),
    (788, 806, "fusion peptide (S2)"),
    (807, 911, "S2 region between FP and HR1"),
    (912, 984, "HR1 (heptad repeat 1, S2)"),
    (985, 1035, "central helix (S2)"),
    (1036, 1079, "S2 region between CH and CD"),
    (1080, 1135, "connector domain (S2)"),
    (1136, 1162, "S2 region between CD and HR2"),
    (1163, 1213, "HR2 (heptad repeat 2, S2)"),
    (1214, 1234, "transmembrane domain"),
    (1235, 1273, "cytoplasmic tail"),
]

# Receptor-binding motif: the RBD loop that actually contacts ACE2
RBM = (438, 506)

# Residues making direct contact with human ACE2 (Lan et al. 2020)
ACE2_CONTACTS = {417, 446, 449, 453, 455, 456, 475, 486, 487, 489,
                 493, 496, 498, 500, 501, 502, 505}

# NTD antigenic supersite: target of most NTD-directed neutralising antibodies
NTD_SUPERSITE = [(14, 20), (140, 158), (245, 264)]

# NTD recurrent deletion regions, which recur independently across lineages
NTD_RDR = {"RDR1": (60, 75), "RDR2": (139, 146),
           "RDR3": (210, 212), "RDR4": (242, 248)}

# Furin cleavage site at the S1/S2 boundary; cleavage occurs after R685
FURIN_S1_S2 = (681, 685)
S2_PRIME_SITE = 815          # TMPRSS2/cathepsin cleavage, immediately before FP


def domain_of(residue: int) -> str:
    for start, end, name in DOMAINS:
        if start <= residue <= end:
            return name
    return "outside annotated domains"


def sites_of(residue: int) -> list[str]:
    """Every functional site a residue belongs to (may be more than one)."""
    hits: list[str] = []
    if RBM[0] <= residue <= RBM[1]:
        hits.append("receptor-binding motif")
    if residue in ACE2_CONTACTS:
        hits.append("direct ACE2 contact")
    if any(a <= residue <= b for a, b in NTD_SUPERSITE):
        hits.append("NTD antigenic supersite")
    for name, (a, b) in NTD_RDR.items():
        if a <= residue <= b:
            hits.append(f"NTD recurrent deletion region {name}")
    if FURIN_S1_S2[0] <= residue <= FURIN_S1_S2[1]:
        hits.append("furin S1/S2 cleavage site")
    if residue == S2_PRIME_SITE:
        hits.append("S2' cleavage site")
    return hits


# --------------------------------------------------------------------------- #
# Curated notes for individual substitutions/deletions.
#
# Only mutations actually observed in this study's 20 sequences are listed, so
# nothing here is speculative filler. Each note states the documented
# phenotype, not an inference drawn from this dataset.
# --------------------------------------------------------------------------- #
FUNCTIONAL_NOTES: dict[str, str] = {
    # --- lineage-defining for Alpha (B.1.1.7), dominant in the European cohort
    "del69-70": (
        "Deletion of H69/V70 in NTD RDR1. Increases the proportion of cleaved, "
        "fusion-competent spike and raises infectivity; also the cause of "
        "S-gene target failure in some diagnostic PCR assays."),
    "del144": (
        "Deletion of Y144 inside the NTD antigenic supersite. Abolishes binding "
        "of several NTD-directed neutralising antibodies (immune escape)."),
    # Single-residue keys for the same two deletions, so a sequence that retains
    # only one of the pair is still annotated.
    "del69": (
        "Deletion at H69, part of the H69/V70 pair in NTD RDR1. Increases the "
        "proportion of cleaved, fusion-competent spike and raises infectivity; "
        "also the cause of S-gene target failure in some PCR assays."),
    "del70": (
        "Deletion at V70, part of the H69/V70 pair in NTD RDR1. Increases the "
        "proportion of cleaved, fusion-competent spike and raises infectivity; "
        "also the cause of S-gene target failure in some PCR assays."),
    "N501Y": (
        "RBD residue in direct contact with ACE2. Increases spike/ACE2 binding "
        "affinity and is a major contributor to the transmissibility of Alpha, "
        "Beta, Gamma and Omicron."),
    "A570D": (
        "SD1 substitution that shifts the equilibrium between the open and "
        "closed spike conformations; lineage-defining for Alpha."),
    "D614G": (
        "SD2 substitution that became globally dominant during 2020. Stabilises "
        "the spike trimer and increases infectivity and transmissibility; now "
        "present in essentially all circulating lineages."),
    "P681H": (
        "Immediately adjacent to the furin S1/S2 cleavage site. Enhances furin "
        "cleavage efficiency, which promotes cell-surface entry."),
    "T716I": (
        "S2 substitution lineage-defining for Alpha; contributes to the "
        "conformational changes required for membrane fusion."),
    "S982A": (
        "Central-helix substitution in S2, lineage-defining for Alpha; alters "
        "inter-protomer packing of the trimer."),
    "D1118H": (
        "Connector-domain substitution in S2, lineage-defining for Alpha; "
        "associated with increased spike stability."),

    # --- characteristic of the C.36 / C.36.3 lineages in the Egyptian cohort
    "S12F": (
        "Substitution in the signal peptide region; a marker of the C.36 "
        "lineage family with no established effect on entry."),
    "W152R": (
        "NTD substitution inside the antigenic supersite. Substitutions at "
        "position 152 reduce binding of NTD-directed neutralising antibodies."),
    "R346S": (
        "RBD substitution outside the receptor-binding motif, at a position "
        "targeted by class 3 neutralising antibodies; associated with reduced "
        "neutralisation by some monoclonals."),
    "L452R": (
        "RBD substitution that both increases ACE2 affinity and reduces "
        "neutralisation by class 2 antibodies; lineage-defining for Delta and "
        "Epsilon and present in the C.36.3 lineage."),
    "Q677H": (
        "Substitution five residues upstream of the furin S1/S2 cleavage site; "
        "has arisen repeatedly and independently in many lineages, suggesting "
        "selection on cleavage efficiency."),
    "A899S": (
        "S2 substitution between the fusion peptide and HR1; a C.36 lineage "
        "marker with no established phenotype."),
    "A1020S": (
        "S2 substitution near the central helix; a C.36 lineage marker with no "
        "established phenotype."),
    "D936H": (
        "HR1 substitution; positions in HR1 contribute to the six-helix bundle "
        "that drives membrane fusion."),
    "T95I": (
        "NTD substitution near the antigenic supersite, recurrent across "
        "several lineages including Iota and Omicron BA.1."),
    "D138H": (
        "NTD substitution adjacent to the antigenic supersite; also seen in "
        "the Gamma lineage."),
    "G142D": (
        "NTD substitution within the antigenic supersite, recurrent in Delta "
        "and Omicron."),
    "E484K": (
        "RBD substitution in the receptor-binding motif. A principal immune "
        "escape mutation: it sharply reduces neutralisation by convalescent "
        "and vaccine sera; lineage-defining for Beta and Gamma."),
    "E484Q": (
        "RBD receptor-binding-motif substitution at the same position as "
        "E484K; associated with modestly reduced antibody neutralisation."),
    "K417N": (
        "RBD ACE2-contact residue; reduces neutralisation by class 1 "
        "antibodies. Lineage-defining for Beta."),
    "T478K": (
        "RBD receptor-binding-motif substitution lineage-defining for Delta; "
        "alters the electrostatics of the ACE2 interface."),
    "P681R": (
        "Adjacent to the furin S1/S2 cleavage site; a stronger enhancer of "
        "cleavage than P681H and lineage-defining for Delta."),

    # --- defining the two non-Alpha European sequences in the reference cohort
    "A222V": (
        "NTD substitution defining lineage B.1.177 (EU1), which expanded across "
        "Europe from Spain in summer 2020. No measurable effect on "
        "transmissibility or antigenicity has been demonstrated; its spread is "
        "attributed to travel-related founder effects rather than selection."),
    "N439K": (
        "RBD substitution in the receptor-binding motif, defining the B.1.258 "
        "and B.1.141 lineages. Modestly increases ACE2 binding affinity while "
        "reducing neutralisation by some monoclonal antibodies and convalescent "
        "sera."),

    # --- observed here with no established phenotype. Listed explicitly so the
    #     report can say "no documented effect" rather than leaving a blank that
    #     might be mistaken for an un-checked position.
    "V6A": "Signal-peptide substitution; no established effect on spike function.",
    "L5F": ("Signal-peptide substitution that has arisen repeatedly in many "
            "lineages; no established effect on spike function."),
    "G75V": ("NTD substitution outside the antigenic supersite; no established "
             "phenotype in this lineage context."),
    "T208M": "NTD substitution; no established phenotype.",
    "A684V": ("SD2 substitution close to the S1/S2 cleavage site; no "
              "established phenotype."),
    "A871S": ("S2 substitution between the fusion peptide and HR1; no "
              "established phenotype."),
    "V951L": ("HR1 substitution in S2; no established phenotype, though HR1 "
              "contributes to the six-helix bundle that drives fusion."),
    "L1203F": "HR2 substitution in S2; no established phenotype.",
    "K1266R": ("Cytoplasmic-tail substitution, downstream of the regions "
               "involved in receptor binding and fusion; no established "
               "phenotype."),
}


def note_for(label: str) -> str:
    return FUNCTIONAL_NOTES.get(label, "")
