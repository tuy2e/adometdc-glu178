# p31 summary — the nine runnable audit items (`1_reports/CLAUDE_CODE_QUEUE.md`)

Run 30 Nov 2026, in the order 3, 1, 2, 4, 5, 6, 7, 8, 9. Each item has its own report.

- No existing result file was modified.
- No git commit.
- RESEARCH_LOG.md, aim1_settings.json, sites/ and Marc's models were not touched.

## Contradictions with existing repo files (listed first)

1. **`1_reports/RESEARCH_LOG.md` line 335**:
   - What it says: "A0A1D2AC22 … is now confirmed in genome-derived proteomes".
   - That rests on a q3 proteome-scan call that **failed**. For this truncated query, the scan reported 10-12
     "fusions" per proteome, from 252-aa to 5,798-aa proteins, so the call carries no information.
   - A0A1D2AC22 should go back to "transcriptome-only, weak". Item 4, `p31_q3_notes.md`.
2. **`results/trackB_fusion_validation.md` lines 101-108 and the queue itself**:
   - They say q3 was "never run" / "not yet run". It **was run on 19 Nov**, and all five outputs are in
     `results_81/`.
   - It was not re-run, because that would overwrite them (rule 3). Item 4.
3. **The queue, item 1**: says the Pfam spans are in `results/p10_all_fusions.tsv`. That file has no span
   columns; `results/p7_linkers.tsv` has them. Minor. Item 1.
4. **The queue, item 5**: says the p27 scanner's docstring states "sensitive only above ~50 %". The docstring
   does not say this. Minor. Item 5.

## One line per item

| # | item | found | control | effect on existing claims |
|---|---|---|---|---|
| 3 | FJ223132 *Grateloupia* ODC | **Standalone** 420-aa ODC: PF02784 + PF00278, no PF01536, K69 and C360 kept. Only 92 nt upstream are cloned, so an upstream exon can't be fully excluded | **passed** (hmmscan finds PF01536 in the *G. chorda* fusion) | answers `trackB_red_algal_pattern.md` l.191; **no rewrite of the main claim needed** |
| 1 | junction RNA for 7 intron-in-linker fusions | **nothing: item stopped** | **FAILED**: the URL-API tblastn of the *Klebsormidium* control (`tsa_nt` + ENTREZ_QUERY) sat at WAITING for 60 min (RID GVBVBTKD016), as in p15. No species searched, no results table | none: the 7 fusions remain without junction RNA evidence |
| 2 | pyruvoyl ADC in *G. chorda* | UniParc: **0** PF01862, **0** PF02675; the fusion is the **only** PF01536 protein. Genome scan (p27 scanner): background only | UniParc **passed** (3/3). Scanner **passed** at 100 %, but that does not show sensitivity at low identity, so the genome negative **does not count** | "no route to putrescine": **supported at the annotation level; not yet at the genome level** |
| 4 | q3 junction introns and other assemblies | Part A: 0/15 linker introns are outliers (**no positive control run**, so uninformative). Part B: the fusion recurs in independent strain annotations of *Auxenochlorella* (A0A087SFF4), *Chloropicon* and *Pycnococcus* | Part B **passed** (own-proteome control in 4/4 rows). Part A: **none** | supports those 3 fusions; **contradicts** RESEARCH_LOG l.335 (see above) |
| 5 | 3 unannotated *Gracilaria* genomes | *G. bursa-pastoris*: fusion present, **48.9 %** (single ORF window). *G. salicornia* and *G. parvispora*: background only (fragmented assemblies) | **passed** (NBIV01 100 %); detection shown at 48.9 % | p27's "~45 %" checked for 1 of 3. dN/dS stays impossible (99.6 % or 48.9 %). Adds the fusion in a **second Gracilariales genus** |
| 6 | the two *Apatococcus fuscideae* fusions | **Shared origin**: linker 65 % (z 15), one junction intron 78 % over 302 nt (z 60), 5′ flank 83 % and 5′ neighbour genes 85-93 %. 3′ side untestable (contig end). Paralogue versus second haplotype is unresolved | **passed** (the fusion proteins detected as homologues, z 232) | supports `trackB_fusion_validation.md`'s "duplicated real gene". The two copies are **not independent** confirmations |
| 7 | *Pycnococcus* assemblies independent? | **Yes**: strain CCAP 190/2 (UK; Sanger, PacBio) versus NIES-2893 (Japan; NIES, MiSeq + Nanopore). UniProt built A0A830HJR7 from **BNJQ01000011**. A third strain (CCMP1203) annotation also has the fusion (q3) | n/a (metadata lookups) | **supports** the 24 Nov "two independent assemblies" claim |
| 8 | *Adiantum* TSA contig GLJD01021603.1 | The whole TSA project GLJD01 sits at **84-87 %** to the genome (2 unrelated contigs over ~99 % of length; 1 no hit). The fusion contig's 82.6 % reproduces. Not a paralogue: an orthologue from a divergent fern lineage (or a misidentified sample) | **passed** (the genome's fusion locus returns 100 % at its exact coordinates) | supports "do not claim two *Adiantum* copies" and **rules out** a chimera. Indirectly supports that the fused gene is expressed across the junction in a related fern |
| 9 | *Vitrella* Woo 2015 Fig 2 supp 3 | A KEGG pathway map. **No protein or domain is drawn.** ODC → spermidine → spermine arrows are coloured as present in *Plasmodium, Chromera, Vitrella*. The text never mentions ODC, AdoMetDC or a fusion | n/a | **flagged for Tui. No novelty verdict recorded** |

## Things for you to decide

- **Item 1:** run the 8 junction queries on the web form (control first; the queries are in
  `data/p31_blast/p31_junction_queries.fasta`), or choose another route (options in `p31_junction_rna.md`).
- **Contact email (queue rule 4):** it was **not** sent, because of your standing no-identifier rule. Tell me if
  you want it included.
- **Item 9:** look at the figure yourself (`data/p31_literature/`).
- **RESEARCH_LOG l.335** (A0A1D2AC22): needs your correction; I don't edit that file.

## Files written

All under `C:\Users\Soniya\Documents\GitHub\adometdc-glu178\9_dataset_survey\`.

- **Reports:** `results/p31_fj223132.md`, `p31_junction_rna.md`, `p31_pyruvoyl_adc.md`, `p31_q3_notes.md`,
  `p31_gracilaria_genomes.md`, `p31_apatococcus.md`, `p31_pycnococcus.md`, `p31_adiantum_contig.md`,
  `p31_vitrella_figure.md`, and this file.
- **Scripts:** `scripts/p31_fj223132.py`, `p31_junction_rna.py`, `p31_pyruvoyl_adc.py`, `p31_gracilaria_genomes.py`,
  `p31_apatococcus.py`, `p31_adiantum_contig.py`.
- **Raw data:** `data/p31_blast/`, `data/p31_pyruvoyl/`, `data/p31_gracilaria/` (incl. 406 MB of genomes),
  `data/p31_apatococcus/`, `data/p31_pycnococcus/`, `data/p31_adiantum/`, `data/p31_literature/`.
