# p31 item 7 — *Pycnococcus*: are the two genome assemblies independent?

**Answer: yes, independent.** The assemblies come from two different strains collected on opposite sides of
the world, by two different institutes, using different sequencing technologies, under separate BioSamples and
BioProjects. The 24 Nov claim of "two independent genome assemblies" (`data/p25_blast_results/README.md`,
RID GAMH8U9D014) is **supported**. One precision: CAKZSG01 is the *alternate-haplotype* assembly of its
project, not the primary one.

UniProt built **A0A830HJR7 from BNJQ01000011** (the Japanese NIES assembly).

This item is a set of metadata lookups, not a search, so the positive-control rule does not apply. Every
value below comes from a saved API response in `data/p31_pycnococcus/`.

## The two assemblies

| | CAKZSG010000024.1 | BNJQ01000011.1 |
|---|---|---|
| assembly | GCA_938743315.1 "ucPycProv1.1 **alternate haplotype**" (the primary is GCA_938743325.2, ucPycProv1.2) | GCA_015473125.1 "Ppro_1.0" |
| WGS project | CAKZSG01 | BNJQ01 |
| BioProject | PRJEB52401 (Darwin Tree of Life) | PRJDB10693 |
| BioSample | SAMEA7524508 (tolid ucPycProv1, specimen SAN0000882) | SAMD00253459 |
| strain / culture | **CCAP 190/2** (Culture Collection of Algae and Protozoa) | **NIES-2893** (National Institute for Environmental Studies) |
| where collected | United Kingdom: Argyll, Mull, Loch Scridain, marine (collected 2011) | Japan: Sendai Bay (collected 19 Jul 2012) |
| submitter / sequencing centre | Wellcome Sanger Institute (sample brokered by the Earlham Institute) | National Institute for Environmental Studies |
| technology | PacBio + Arima2 Hi-C | Illumina MiSeq + Nanopore MinION |
| released | 2 May 2022 | 11 Nov 2020 |

Nothing is shared: strain, sample, project, centre and technology all differ. Two assemblies built from
different strains with different read types cannot be the same data deposited twice.

## Which assembly UniProt used

UniProt A0A830HJR7 (`data/p31_pycnococcus/uniprot_A0A830HJR7.json`) cross-references EMBL **BNJQ01000011**,
protein **GHP05811.1**, genomic DNA, and proteome **UP000660262** ("Unassembled WGS sequence"). It was first
public on 29 Sep 2021.

So the BNJQ01 hit is the same locus the UniProt entry came from. The CAKZSG01 hit is the independent
assembly, and it is the one that confirms the gene.

## Two observations to flag (not contradictions)

1. `results/p19_report.md` line 59 and `results/p22_census.md` line 24 list the *Pycnococcus* proteome as
   **UP001767053** (assembly GCA_049487715.1, Université Laval, strain CCMP1203). A0A830HJR7 itself belongs to
   **UP000660262** (BNJQ01). Both are proteomes of the same species, and those reports used UP001767053 for
   the census and BUSCO, which is a legitimate choice. But it means the census proteome is **not** the
   annotation the fusion entry comes from. Not changed; flagged only.
2. There are actually **five** *P. provasolii* assemblies in NCBI, not two:
   - two Laval assemblies of CCMP1203 (GCA_049487715.1 and GCA_049487705.1, the same BioSample SAMN29039285);
   - two Sanger haplotypes;
   - the NIES assembly.

   The Laval assemblies were not part of the 24 Nov genome search. However, the q3 proteome scan of
   19 Nov (`results_81/q3_proteome_scan.tsv`) covered the Laval annotation, **UP001767053 / GCA_049487715.1**.
   It found a fusion there: **UPI003D3B712B, 856 aa**, the same length as A0A830HJR7 but a separate UniParc
   entry, so the sequence differs somewhere. That is a **third strain** (CCMP1203), from a third institute, with
   the fusion in its own annotation. One caveat: this comes from a gene annotation, not from a junction read
   through a genome. The q3 scan also called the fusion in UP000660262 (BNJQ01), which is the positive control
   for that scan.

## Not done

- No new search. The 100 % junction hits themselves come from RID GAMH8U9D014 and were not re-run.
- The two Laval CCMP1203 assemblies were not searched at the genome (nucleotide) level for the junction.
  Only their protein annotation was checked, by q3 on 19 Nov.

Raw files: `data/p31_pycnococcus/datasets_taxon.json`, `biosample_SAMEA7524508.json`,
`biosample_SAMD00253459.json`, `uniprot_A0A830HJR7.json`.
