# p31 item 5 — three unannotated *Gracilaria* genomes: does one give a usable dN/dS congener?

**Answer: no usable congener.**

- ***G. bursa-pastoris*** carries the fusion. One continuous single-frame match covers query 26-728 of A0A2V3IZY9
  at **48.9 % protein identity**: AdoMetDC part 56.1 %, linker 32.4 %, ODC part 46.2 %.
  - That is roughly the ~45 % that `p27_report.md` expected.
  - At under 50 % amino-acid identity, synonymous sites are saturated, so this pair is far too divergent for
    dN/dS. It sits at the opposite extreme from the 99.6 % NFUL01 pair.
- ***G. salicornia*** and ***G. parvispora***: nothing above background.
  - By rule 2 that is **not** "absent". It means no window scored like a homologue, in assemblies that are
    highly fragmented (contig N50 10 kb and 679 bp).

Script: `scripts/p31_gracilaria_genomes.py`, which reuses `p27_genome_scan.py` unchanged. Raw files in
`data/p31_gracilaria/`:
- `run.txt`: the full log, every window aligned;
- `p31_gracilaria_scan.tsv`;
- `CONTROL_STATUS.txt`;
- `dataset_report.json`: NCBI Datasets metadata;
- `genomes/`: the three downloaded FASTA files (406 MB).

## Control

- **Positive control, NBIV01 (run first): PASSED.** A0A2V3IZY9 was window #1: NBIV01000020.1 +3, query 1-730,
  100.0 %, score 3,851.
- The rest of NBIV01's top 15 scored **46-96**. That is the background against which the other genomes are read.
  - Those windows are short, ODC-half-only alignments at 34-54 %.
  - None of them is one of the p28 named loci. They are the Gly-rich low-complexity matches p28 described.
- **Sensitivity actually shown.**
  - The queue says the scanner's docstring states "only sensitive above about 50 %". The docstring does not
    say that.
  - What this run does show: at **48.9 %**, *G. bursa-pastoris* still gave 49 distinct 5-mer seeds and a score
    of 1,411, about 15 times the background maximum.
  - So a full-length, single-exon homologue near 50 % on one contig is found easily.
  - What is **not** shown: sensitivity well below 50 %, or for a gene broken across many short contigs or many
    exons.

## Per genome

| assembly | species | submitter | size, contigs, contig N50 | best window | identity | score | verdict |
|---|---|---|---|---|---|---|---|
| GCA_990207023.1 (urGraBurs1.1) | *G. bursa-pastoris* | Genoscope, 2026-11-22 | 104.2 Mb, 117 contigs, N50 2.88 Mb | OZ587205.1 frame −2, query 26-728, 679 cols | **48.9 %** (AdoMetDC 56.1 / linker 32.4 / ODC 46.2) | **1,411** | **fusion present**, single uninterrupted ORF window |
| GCA_049174655.1 | *G. salicornia* | Iridian Genomes, 2025-03-29 | 165.7 Mb, 24,637 contigs, N50 10.0 kb | JBMBRG010014743.1 +3, query 375-602 | 34.6 % | 88 | background (≤ NBIV01's own runner-ups) |
| GCA_042902725.1 | *G. parvispora* | Iridian Genomes, 2024-10-10 | 114.9 Mb, 165,835 contigs, N50 679 bp | JBHZFV010091184.1 +3, query 486-668 | 34.3 % | 84 | background |

*G. bursa-pastoris* detail:
- The second-best window on the same chromosome, OZ587205.1 −2, query 654-668, is the same locus (a 15-aa
  piece).
- The fusion's query positions 1-25 fall outside the alignment.
- The match is in one frame with no stop codon breaking it, so it is consistent with a **single-exon** gene,
  as in *G. chorda* (p23).
- I did not translate the ORF out or check its start codon, stop codon or catalytic sites.

## What this means for existing claims

- `p27_report.md` said these three were "expected to sit near 45 %":
  - **checked for *G. bursa-pastoris*:** 48.9 %, consistent;
  - **not checkable** for *G. salicornia* and *G. parvispora* with this scanner.
- dN/dS for *Gracilariopsis* stays impossible with the congeners available:
  - NFUL01 is too close (99.6 %);
  - *G. bursa-pastoris* is too far (48.9 % protein);
  - nothing in between was found.
- **New supporting point:** the fusion is present in a second genus of Gracilariales, *Gracilaria*, on a
  chromosome-level assembly from an independent group (Genoscope). It is a single-ORF locus. That adds to the red-algal fusion evidence.
- No existing file changed.

## Not done

- No extraction of the *G. bursa-pastoris* ORF, Pfam check or catalytic-residue check.
  - 💡 Claude's suggestion (not Marc's protocol), mentioned only: that would show whether its ODC half is degraded
    like *G. chorda*'s. It would be one more red-algal data point for the main claim.
- No sensitive (tblastn-class) search of *G. salicornia* and *G. parvispora*. With N50s of 10 kb and 679 bp, a
  gene may be split across contigs, which this scanner handles poorly.
