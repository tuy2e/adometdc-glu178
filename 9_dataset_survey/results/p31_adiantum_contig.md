# p31 item 8 — where the *Adiantum* TSA contig GLJD01021603.1 comes from

**Answer: the whole TSA project GLJD01 sits at about 84-87 % nucleotide identity to the *A. capillus-veneris*
genome, not ~100 %.**
- Two unrelated contigs from the project align across 98-100 % of their length at **86.6 %** and **84.1 %**.
- The fusion contig sits at 82.6 %.
- So GLJD01021603.1 is **not** the odd one out. It is a normal member of a transcriptome that comes from a
  different organism, or a strongly divergent lineage, from the plant that was sequenced for the genome.
- That rules out "a real paralogue missing from the genome assembly" as the explanation. A paralogue would not
  explain why ordinary unrelated genes are also at 84-87 %.

Which sample is "not *A. capillus-veneris*", the TSA or the genome, cannot be decided from these data (see
below). Either way, GLJD01021603.1 is the orthologue of the chromosome-10 fusion in another fern lineage, **not
a second copy**. The existing retraction stands, and the reason is now known.

Script: `scripts/p31_adiantum_contig.py`. Raw files:
- `data/p31_blast/p31a_*.xml` and `.rid`: the RIDs below;
- `data/p31_adiantum/p31_adiantum_blastn.tsv`, `run.txt`, `CONTROL_STATUS.txt`;
- the GenBank, BioSample and BioProject records (`*.gb`, `biosamples*.json`, `bioproject_esummary.json`,
  `genome_report.json`).

## Method

- NCBI BLAST URL API, blastn (not megablast), against `WGS_VDB://JABFUD02`, the database the 23 Nov web search
  used (RID GAMFFYRW016).
- One search at a time, polled every 60 s.
- No email or personal identifier was sent (your standing rule; queue rule 4 asked for an email, and this is
  flagged in `p31_junction_rna.md`).

**Positive control (run first): PASSED.** The genome's own fusion locus was fetched from NCBI and searched:
JABFUD020000010.1 positions 56,240,364-56,241,020, 657 nt. It came back as the top hit, 100.0 % identity, 100 %
coverage, at exactly those coordinates (RID GVFDDYJM014). The search works, and a same-species sequence
returns ~100 %.

## Results

| query | length | best genomic hit | query coverage | identity (all HSPs) | E (best HSP) | RID |
|---|---|---|---|---|---|---|
| **control**: fusion locus | 657 nt | JABFUD020000010, 56,240,364-56,241,020 | 100 % | **100.0 %** | — | GVFDDYJM014 |
| **GLJD01021603.1** (the fusion contig) | 2,433 nt | JABFUD020000010, 56,241,884-56,239,459 (the fusion locus) | 99.7 % | **82.6 %** | 0 | GVFH97Z9014 |
| GLJD01000100.1 | 465 nt | no real hit (best: chr14, 26 nt) | ≤ 15 % | — | 0.28 | GVFN4ZAP014 |
| GLJD01005000.1 | 2,610 nt | JABFUD020000007, chr 7 | 98.4 % | **86.6 %** | 1.8e-177 | GVFT1T7D014 |
| GLJD01015000.1 | 1,113 nt | JABFUD020000020, chr 20 | 99.9 % | **84.1 %** | 1.2e-105 | GVFWWPNK014 |

- The 23 Nov figure for the fusion contig (82.6 %, full length, same locus) **reproduces exactly**.
- GLJD01000100.1 has no hit. A 465-nt Trinity fragment may be UTR, a gene absent from the assembly, or another
  organism. It says nothing either way.
- None of the three project contigs that hit the genome reaches even 90 %. The queue's test was: ~99-100 % means
  this contig is the odd one out; ~82 % means the whole project is a different organism. **The result is the
  second.**
- Caveat: this rests on 2 informative contigs plus the fusion contig, out of 27,249. It is a small sample, but
  both informative contigs agree, and so do their second- and third-best hits (73-80 %).

## Record metadata

| | TSA GLJD01 | genome JABFUD02 (GCA_014529385.2) |
|---|---|---|
| organism on record | *Adiantum capillus-veneris* | *Adiantum capillus-veneris* |
| BioProject | PRJNA1180065, "**Gymnosperm ovule transcriptomes**", New York Plant Genomics Consortium, registered 30 Oct 2024 | PRJNA593372 |
| submitter | New York University | Agricultural Genomics Institute at Shenzhen, CAAS (released 5 Jul 2022) |
| BioSample(s) | SAMN44512100-105: 3 developing-spore samples (2017) and 3 young-leaf samples (2012), all "USA: New York Botanical Garden" | SAMN13476257: isolate H3, leaf, location "missing" |
| assembly | Trinity 2.15.0, Illumina NextSeq, 27,249 contigs; TSA released 14 Nov 2025 | chromosome-level |

## Reading (for you to judge)

- About 85 % nucleotide identity across ordinary coding genes is far below what two plants of one species give.
  It looks like a different species, and probably more distant than a sister species.
- Two explanations fit:
  - (i) the New York Botanical Garden plants used for GLJD01 are another *Adiantum* (or other fern) labelled as
    *A. capillus-veneris*;
  - (ii) the genome's sample (isolate H3, origin "missing") is the misidentified one.
- These data cannot tell which. A sequence from a vouchered *A. capillus-veneris* would.
- The BioProject is mainly about gymnosperms. Cross-sample contamination inside that project is possible, but it
  would not explain a whole fern transcriptome sitting uniformly at about 85 % to a fern genome. Misidentification
  fits better.

## What this means for existing claims

- `data/p25_blast_results/README.md`: "do not write that *Adiantum* has two fusion genes" — **supported**, with a
  reason now given: the contig is an orthologue from a divergent lineage, not a paralogue.
- The README's two possible explanations were contamination or chimeric assembly. A **chimera is ruled out**:
  the contig aligns across 99.7 % of its length to one locus. Contamination in the narrow sense, one foreign
  transcript, is unlikely, because the whole project is uniformly divergent.
- The *Adiantum* fusion itself, the single exon on chromosome 10, is unaffected. And an ~85 %-divergent fern
  lineage expressing the same fused gene, across the junction, is **independent support that the fusion is
  real and expressed**: its RNA spans the junction.
  - Whose species it is remains unresolved, so it should be cited as "a related fern transcriptome", not as
    *A. capillus-veneris*.
- No existing file changed.

## Not done

- No nt-wide blastn of the GLJD01 contigs to name the source species. 💡 Claude's suggestion (not Marc's
  protocol), mentioned only: blastn GLJD01005000.1 against nt with no organism filter, or check its rbcL/matK
  if present.
- Only 3 unrelated contigs, as the queue specified.
