# p31 item 6 — the two *Apatococcus fuscideae* fusions: duplicated real gene, or two independent merges?

**Answer: shared origin, not two independent merges.** The two loci share three things that two independent
gene-prediction merges would not share:

1. a homologous **linker**: 64.9 % amino-acid identity, z 15;
2. a homologous **junction intron**: 78.1 % nucleotide identity over 302 nt, z 60;
3. homologous **upstream sequence**: 82.8 % over 261 nt just upstream of the start codon, z 119, and the
   immediate 5′ neighbouring gene, on the same strand, matches at 85-93 %.

The fused gene and its 5′ neighbourhood were copied as one unit.

The 3′ side **cannot be tested**. A0AAW1STH3 runs off the start of its contig, leaving only 805 nt beyond the
gene, and no downstream gene.

One alternative is not excluded: that the second locus is a co-assembled second haplotype (see Caveat) rather
than a paralogue. Either way, the fused architecture predates the split between the two copies,
which is what the "duplicated real gene vs two merges" question asks.

Script: `scripts/p31_apatococcus.py`. Raw files in `data/p31_apatococcus/`:
- `JALJOV010000515.1.gb` and `JALJOV010001043.1.gb`: NCBI efetch, gbwithparts, unedited;
- `run.txt`: the full log;
- `p31_apatococcus_comparisons.tsv`: every comparison;
- `CONTROL_STATUS.txt`.

(ENA returned the WGS master record instead of the contigs, so the contigs came from NCBI. The cached CDS
joins in `data/ena/` agree with these coordinates.)

## Method

- Both loci were put in gene orientation.
- Every comparison is a local alignment scored against 50 shuffles of the second sequence (same composition).
  - Proteins: BLOSUM62, gap 11/1.
  - Nucleotides: match 2, mismatch −3, gap 5/2, blastn-like.
- "Similar" means z ≥ 8 **and** a score above every shuffle. This rule was set before the run.

**Positive control: PASSED.** The two fusion proteins must be detected as homologous. They were: score 1,539
against a shuffled maximum of 62 (z 232), 78.4 % identity over 398 columns. The control shows the method
detects paralogues at this distance. So a "not similar" below is a real absence of similarity at that level,
not a blind spot.

## The two loci

| | A0AAW1T1C3 (WJX84_010671) | A0AAW1STH3 (WJX84_010316) |
|---|---|---|
| contig | JALJOV010000515.1, 57,305 bp, + strand, gene 8,621-16,661 | JALJOV010001043.1, 38,502 bp, − strand, gene complement(<806..4,883) |
| protein | 727 aa, complete | 411 aa, **partial: C-terminus runs off the contig** |
| exons | 9 | 6 |
| introns, nt (after residue) | 473 (125), **465 (322)**, **549 (338)**, 539 (398), 472 (470), 2,589 (524), 410 (577), 360 (650) | 561 (127), 204 (223), **455 (256)**, **531 (280)**, 1,092 (340) |
| 5′ flank available | 5,000 nt | 5,000 nt |
| 3′ flank available | 5,000 nt | **805 nt (contig end), no gene** |

## Results

| comparison | identity | aligned | z | verdict |
|---|---|---|---|---|
| **CONTROL**: whole fusion proteins | 78.4 % | 398 aa | 232 | similar |
| AdoMetDC part | 77.5 % | 218 aa | 191 | similar |
| **linker** | **64.9 %** | 37 aa | **15** | **similar** |
| PLP part | 94.1 % | 118 aa | 112 | similar |
| **junction intron** T1C3 549 nt (after res 338) vs STH3 531 nt (after res 280) | **78.1 %** | 302 nt | **60** | **similar** |
| junction intron T1C3 465 nt (after res 322) vs STH3 455 nt (after res 256) | — | 17 nt | 0.0 | not similar |
| the other 4 intron pairings | — | ≤ 41 nt | ≤ 2.3 | not similar |
| **5′ genomic flank** (5 kb each) | **82.8 %** | 261 nt, about 300-560 nt upstream of each start codon | **119** | **similar** |
| 5′ neighbour: T1C3's WJX84_008249 (same strand, 66 nt upstream) vs STH3's WJX84_008838 (same strand) | **93.1 %** | 173 aa | 120 | similar |
| 5′ neighbour: WJX84_008249 vs STH3's WJX84_002737 (same strand, 432 nt upstream) | 85.0 % | 40 aa | 40 | similar |
| 5′ neighbour: T1C3's WJX84_009648 vs WJX84_008838 | 91.5 % | 82 aa | 75 | similar |
| 3′ genomic flank (T1C3 5,000 nt vs STH3 805 nt) | — | 24 nt | 1.6 | not similar; STH3 has almost no 3′ flank |
| T1C3's 3′ neighbours (7 genes) vs STH3's 5′ neighbours | — | — | ≤ 3.2 | none similar (expected; this is an orientation check) |

## Reading

- **The two halves of the queue's claim separate.** The 549/531 pair of junction introns is the same intron
  (78 % over 302 nt). The 465/455 pair matches in length only; its sequence does not align above background.
  The "near-identical intron structure" in `trackB_fusion_validation.md` is half right. One linker intron is
  shared by descent. The other two are similar in length but not detectably homologous.
- **The linker itself is homologous** (65 %), which two independent merges would not give.
- **5′ synteny holds.** Each locus has a same-strand gene right upstream, and those genes are 85-93 % identical.
  The genomic DNA between gene and neighbour also aligns.
- **3′ synteny cannot be assessed.** The STH3 contig ends inside the gene, as the queue anticipated.

## Caveat: paralogue or second haplotype?

The sequenced material is **strain SAG 2523**. It is a culture-collection isolate of the phycobiont of the
crustose lichen *Fuscidea kochiana* (BioSample SAMN24199001; collected August 1998; `data/ena/KAK9863123.1.embl`).
Because it is a cultured isolate, not a lichen thallus, a mixture of algal genotypes is **less likely**, but not
impossible. A culture can still be non-clonal, and the strain may be heterozygous or polyploid. The similarity
levels fit a duplicated segment or a second haplotype co-assembled with the first:

- fusion 78 %, PLP part 94 %;
- neighbour genes 91-93 %;
- 5′ flank 83 %.

Nothing here tells those apart. Doing so needs read depth over the two contigs, or the same region in another
*A. fuscideae* assembly (there is only one). Under every one of these explanations, the fused gene existed
before the two copies diverged. So the result argues against "two independent merges" either way.

## What this means for existing claims

- `results/trackB_fusion_validation.md` ("fits a duplicated real gene better than two independent merges, but it
  has not been tested"): now tested, and **supported**. One precision: only the 549/531 intron pair is shared
  in sequence.
- The two *A. fuscideae* fusions should not be counted as **independent** confirmations of each other. They are
  copies of one fused locus.
- No existing file changed.

## Not done

- 3′ synteny: impossible with this assembly (STH3 contig end).
- Read-depth or heterozygosity check (paralogue vs second genotype): not done. It would need the SRA reads of
  PRJNA790449.
