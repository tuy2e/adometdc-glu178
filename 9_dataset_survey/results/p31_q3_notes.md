# p31 item 4 — q3: junction introns against the genome background, and other assemblies

## The main finding: q3 was already run, on 19 Nov

The queue (item 4) and `results/trackB_fusion_validation.md` line 101 both say `scripts/q3_fusion_gene_models.py`
was "never run" / "not yet run". **That is wrong.** All five of its output files exist in `results_81/`, dated
19 Nov 2026:

| file | size | written |
|---|---|---|
| `q3_junction_introns.tsv` | 3.3 kB | 19 Nov 14:54 |
| `q3_genome_intron_samples.tsv` | 0.6 kB | 19 Nov 14:54 |
| `q3_assemblies.tsv` | 10.2 kB | 19 Nov 15:09 |
| `q3_proteome_scan.tsv` | 126.6 kB | 19 Nov 15:09 |
| `q3_summary.txt` | 137 kB | 19 Nov 15:09 |

Its download caches (`data/q_ena_genome/*_sample.json`, `data/q_proteomes/`) are present too. Other files
already use its output: `scripts/p15_tblastn.py` and the p22 README read `results_81/q3_assemblies.tsv`.

**I did not re-run it.** It writes to fixed paths in `results_81/`, so re-running would overwrite those five
files, which rule 3 forbids. No fix was needed, because the script did not fail. This file reads what the
19 Nov run produced.

**Contradiction to flag:** `trackB_fusion_validation.md` lines 101-108 ("Still to add … not yet run") are out
of date. Not edited.

## Part A — junction introns against 400 genes from the same annotation

Read from `q3_junction_introns.tsv` and `q3_genome_intron_samples.tsv`:
- 15 linker introns in 10 genes;
- each of 9 annotations sampled at 400 CDS (seed 1);
- **0 of 15 are outliers.**

None is the largest intron of its gene, and none is above its genome's 95th percentile.

| fusion | species | linker intron(s), nt | genome median / p95 | percentile in genome |
|---|---|---|---|---|
| A0A9C7PQ51 | *Galdieria partita* | 53 | 50 / 62 | 65.8 |
| A0A1Y1HLG4 | *Klebsormidium nitens* | 355 | 413 / 1,023 | 37.5 |
| A0AAV8UZF7 | *Rhodosorus marinus* | 73 | 92 / 168 | 7.1 |
| A0AAW1PYA1 | *Myrmecia bisecta* | 342 | 286 / 998 | 59.9 |
| A0A2P6V5T4 | *Micractinium conductrix* | 139, 208, 174 | 200 / 468 | 10.5, 54.2, 33.4 |
| A0A087SFF4 | *Auxenochlorella protothecoides* | 222 | 189 / 561 | 65.1 |
| A0AAD9ING6 | *Prototheca wickerhamii* | 68 | 143 / 432 | 6.5 |
| A0AAW1T1C3 | *Apatococcus fuscideae* | 465, 549 | 520 / 1,281 | 43.2, 53.9 |
| A0AAW1STH3 | *Apatococcus fuscideae* | 455, 531 | 520 / 1,281 | 42.0, 51.7 |
| A0A0G4EYD2 | *Vitrella brassicaformis* | 79, 98 | 81 / 146 | 44.8, 75.3 |

**Control status for Part A: no positive control was run.** The rule was fixed in advance: an outlier must be
the largest intron in its gene *and* above the 95th percentile. The case that motivated it was the q1 sandwich
protein, with 1,125 and 1,456 nt introns against 39-62 nt typical ones. But that genome was not put through
the same 400-gene sampling, so the method was never shown to flag a known merge.

The script's own docstring also says a normal-sized junction intron is **not** evidence that a fusion is real:
a merge can turn intergenic DNA into exons rather than into one long intron.

So Part A can only say: **no warning sign of the q1 type was found**. It cannot say "these are not merges".
This weakens nothing, but it confirms nothing either.

## Part B — other assemblies and proteomes (the stronger part)

**Assemblies.**
- 11 species have ≥ 2 ENA assemblies (`q3_summary.txt` lines 20-86).
- Only 4 fusions had ≥ 2 UniProt proteomes, so only those could be scanned: 8 proteome scans in all.
- For the other species, the extra assemblies are listed in `q3_assemblies.tsv` but have no protein set, and
  were not judged.

**Positive control:** the proteome holding the identical fusion sequence must return it.

| fusion | proteome / assembly | holds identical fusion? | verdict | fusion protein hit |
|---|---|---|---|---|
| A0A087SFF4 *Auxenochlorella* | UP000028924 / GCA_000733215.1 | yes (**control**) | fusion | UPI0004FC8AB4 (806 aa) ✔ |
| A0A087SFF4 | UP000279271 / GCA_003709365.1 (strain UTEX 25) | no | **fusion** | UPI000F3C8E83 (806 aa); UPI000F3FDE97 (1,216 aa) |
| A0A5B8MZ45 *Chloropicon* | UP000316726 / GCA_007859695.1 | yes (**control**) | fusion | UPI0011B14B4A (834 aa) ✔ |
| A0A5B8MZ45 | UP000830693 / GCA_023205875.1 (strain RCC138) | yes | fusion | UPI0011B14B4A, the same sequence in a second strain's annotation |
| A0A830HJR7 *Pycnococcus* | UP000660262 / GCA_015473125.1 | yes (**control**) | fusion | UPI0019FB6FA2 (856 aa) ✔ |
| A0A830HJR7 | UP001767053 / GCA_049487715.1 (strain CCMP1203) | no | **fusion** | UPI003D3B712B (856 aa) |
| A0A1D2AC22 *Auxenochlorella* | UP000028924 | no | "fusion" — **not trustworthy** | 12 "fusion" proteins, 252-2,806 aa |
| A0A1D2AC22 | UP000279271 | no | "fusion" — **not trustworthy** | 10 "fusion" proteins, 412-5,798 aa |

- **The control passed in all 4 rows where it applies.** The 4 genuine verdicts are trustworthy, and three of
  them are independent confirmation (marked "no" above, plus the RCC138 *Chloropicon* annotation).
  - *Auxenochlorella* A0A087SFF4: a second strain (UTEX 25) annotation has its own 806-aa fusion.
  - *Chloropicon* A0A5B8MZ45: a second strain (RCC138) carries the identical protein.
  - *Pycnococcus* A0A830HJR7: a third strain (CCMP1203) annotation has its own 856-aa fusion. This adds to
    item 7 (`p31_pycnococcus.md`).
- **A0A1D2AC22 is a failed call.** Its PLP part is only about 65 aa (the truncated protein flagged in p9 and
  in the p14 README). With so short a part, the ≥ 50 % coverage and ≥ 25 % identity thresholds are met by
  short chance alignments inside large unrelated proteins (up to 5,798 aa). These rows should not be cited as
  "fusion found in another assembly". The script has no guard against this. I have flagged it here and changed
  nothing.
- **None of the 7 item-1 species** (*Rhodosorus, Myrmecia, Micractinium, Prototheca, Apatococcus × 2, Vitrella*)
  had a second proteome. Part B therefore gives them no independent check.
  - *Prototheca* has 7 ENA assemblies.
  - *Micractinium conductrix* has 3: two versions of the same SAG 241.80 project, plus one from PRJEB104497.
  - These are candidates for a nucleotide-level search, but none has a protein set.

## What this means for existing claims

- **Contradicted (stale text):** `trackB_fusion_validation.md` ("q3 not yet run").
- **Supported:** the *Auxenochlorella* (A0A087SFF4), *Chloropicon* and *Pycnococcus* fusions recur in
  independent strain annotations.
- **CONTRADICTED:** `1_reports/RESEARCH_LOG.md` line 335 says: "`A0A1D2AC22` was one of the three
  **transcriptome-only** proteins set aside as weak. It is now confirmed in genome-derived proteomes."
  - That rests on the A0A1D2AC22 rows above, and those calls are not trustworthy.
  - The scan "found" 10-12 fusions per proteome for this query, including proteins of 252 aa and 5,798 aa.
  - The *genuine* fusion in those proteomes (UPI0004FC8AB4, 806 aa) is A0A087SFF4's own sequence. It is in the
    hit list, but so is much else, so the call cannot tell A0A1D2AC22 apart from noise.
  - A0A1D2AC22 should go back to "transcriptome-only, weak" unless a better test confirms it.
  - RESEARCH_LOG.md was not edited (Tuy's rule). Flagged here only.
- `RESEARCH_LOG.md` line 334 also correctly records that q3 was run. So the stale text is only in
  `trackB_fusion_validation.md` and the queue.
- Part A changes nothing: no outliers, and no demonstrated sensitivity.

## Not done

- q3 was not re-run. The existing outputs were not overwritten.
  - 💡 Claude's suggestion (not Marc's protocol), mentioned only: re-run it with its output directory pointed at
    a new folder, to check reproducibility against UniProt and ENA as they are now.
  - 💡 Also mentioned only: a Part A positive control, putting the q1 sandwich gene through the same sampling.
- No nucleotide search of the extra *Prototheca* and *Micractinium* assemblies.
