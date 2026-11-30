# p31 item 2 — pyruvoyl-type arginine decarboxylase in *Gracilariopsis chorda*

**Summary.**

- **(a) The *G. chorda* protein annotation has no pyruvoyl-ADC.** UniParc returns 0 proteins with PF01862 and
  0 with PF02675 for taxon 448386. The query syntax was controlled and works.
- The same check also shows that the fusion is *G. chorda*'s **only** PF01536 (eukaryotic AdoMetDC-family)
  protein. So the annotation holds no second AdoMetDC-fold protein that could be an AdoMetDC-derived ADC.
- **(b) The genome scan's negative does not count as evidence of absence.** The scanner's control passed (the
  fusion was recovered at 100 %). But that control shows sensitivity only at ~100 % identity. An archaeal or
  bacterial pyruvoyl-ADC against a red-algal gene would sit far below that, and the scan was never shown to
  find a hit at that distance. By rule 2, part (b) is "not found by a method of unshown sensitivity", **not**
  "absent".
- **Net:** the hole in the "no route to putrescine" claim is narrowed, not closed. No annotated *G. chorda*
  protein carries either pyruvoyl-ADC family or a second AdoMetDC-fold domain. An unannotated gene in the
  genome has not been excluded by a sensitive search.

Script: `scripts/p31_pyruvoyl_adc.py`. Raw files in `data/p31_pyruvoyl/`:
- `run.txt`: the full console log;
- `CONTROL_STATUS.txt`;
- `uniparc_*.tsv`: every UniParc response;
- `refs.fasta`: the three query sequences;
- `p31_pyruvoyl_scan.tsv`: every aligned window.

## (a) UniParc domain search

| query | entries | control? | expected | result |
|---|---|---|---|---|
| `taxonomy_id:448386 AND feature_id:PF01536` | 1 (UPI000D9BD423 = A0A2V3IZY9) | yes: syntax and taxon | the fusion | **PASS** |
| `taxonomy_id:243232 AND feature_id:PF01862` (*M. jannaschii*) | 1 (Q57764) | yes: PF01862 is searchable | Q57764 | **PASS** |
| `taxonomy_id:224308 AND feature_id:PF02675` (*B. subtilis* 168) | 2 (incl. O34426, SpeD) | yes: PF02675 is searchable | ≥ 1 | **PASS** |
| `taxonomy_id:448386 AND feature_id:PF01862` | **0** | — | — | none |
| `taxonomy_id:448386 AND feature_id:PF02675` | **0** | — | — | none |

**Limits of (a).**
- UniParc covers only predicted proteins: the Lee 2018 annotation of GCA_003194525.1, plus anything else
  deposited.
- A gene the annotation missed, or split, would not appear.
- The domain calls are InterPro's Pfam assignments to those proteins.

## (b) Six-frame scan of NBIV01 with `p27_genome_scan.py`

The p27 functions `scan()` and `align()` were imported unchanged. `results/p27_genome_scan.tsv` was not touched.

**Control (run first): PASSED.**
- The fusion A0A2V3IZY9 came back as window #1: NBIV01000020.1, frame +3, query 1-730 of 730, **100.0 %**
  identity, 723 distinct 5-mer seeds, Smith-Waterman score 3,851.
- The next windows scored 96 and 79.

**Pyruvoyl queries** (UniProt reviewed; top 15 windows each, all aligned):

| query | family | length | best SW score | best window | longest alignment |
|---|---|---|---|---|---|
| Q57764, PvlArgDC, *M. jannaschii* | PF01862 | 165 aa | **50** | NBIV01000235.1 −3, query 65-97, 33 cols, 30.3 % | 70 cols |
| Q9UWU1, ADC, *S. solfataricus* (AdoMetDC-derived) | PF02675 | 134 aa | **45** | NBIV01000010.1 −1, query 90-98, 9 cols | 53 cols |
| Q9Z6M7, AaxB, *C. pneumoniae* | PF01862 | 195 aa | **44** | NBIV01000025.1 −2, query 9-16, 8 cols | 62 cols |

- **Every one of these 45 windows is background.** The scores are 30-50, set against 3,851 for the control and
  79-96 for the control's own runner-up windows.
- The alignments run 7-70 columns. The "100 %" rows are 7-8-residue exact runs: these are seed matches, not
  homology.
- Each query had 6,000-10,000 windows with ≥ 3 seed hits, the level expected by chance in a 184-million-residue
  translated genome.

**Why this negative does not count.** The p27 scanner seeds on exact 5-mers and aligns only the 15 windows with
the most distinct seeds. Two sequences at 20-30 % identity rarely share an exact 5-mer, so a real but distant
pyruvoyl-ADC would most likely never reach the alignment step. The control shows the scanner finds a 100 %
match. It does **not** show it can find a 25 % match. So no claim of absence is made from (b).

## A note on the queue's premise

The queue groups PF02675 and PF01862 as "pyruvoyl-type ADCs derived from AdoMetDC". On the UniProt annotation,
only the **PF02675** type (crenarchaeal ArgDC, e.g. Q9UWU1) is AdoMetDC-derived. **PF01862** (PvlArgDC, AaxB)
is a separate pyruvoyl family. Both were searched, so this does not change the result. I have not read
Li et al. 2023 (not in the repo), so I can't say which family it describes.

## What this means for existing claims

- The paper's "*G. chorda* has no route to putrescine" is **supported at the annotation level** for pyruvoyl
  ADCs: 0 PF01862, 0 PF02675, and no second PF01536 protein.
- At the genome level it is **not yet supported** for pyruvoyl ADCs: no sensitive search has been done.
- Nothing in the repo is contradicted. No existing file was changed.

## Not done

- No sensitive genome search for a pyruvoyl-ADC (true tblastn, or a profile search). The queue asked for the p27
  scanner, which cannot answer this at low identity.
  - 💡 Claude's suggestion (not Marc's protocol), mentioned only: a web tblastn of Q9UWU1 and Q57764 against
    *G. chorda* WGS (NBIV01) would settle it.
  - A positive control for that run would be a eukaryote with a known pyruvoyl-ADC homolog, or the scanner run
    on a genome known to carry one.
- The *G. gracilis* annotation was not checked for pyruvoyl ADCs. It was not asked for.
