# p34: pyruvoyl-type arginine decarboxylase in *Gracilariopsis chorda* — the sensitive search

Run 30 Nov 2026 on blast.ncbi.nlm.nih.gov. This closes the gap left open by `p31_pyruvoyl_adc.md`, which
could search the annotation but had no sensitive genome search (the p27 six-frame scanner cannot detect a
~25 % match, and its control only demonstrated sensitivity at 100 %).

## Runs

tblastn, database **Whole-genome shotgun contigs (wgs)** filtered by Organism to *Gracilariopsis chorda*,
which resolves to **WGS_VDB://NBIV01 — 1,211 sequences, 92,180,038 letters**. NCBI web defaults otherwise
(BLOSUM62, gap 11/1, no subrange).

| RID | query | family | length | result |
|---|---|---|---|---|
| **GVF587XS014** | **Q9UWU1** ARGDC_SACS2, *Saccharolobus solfataricus* arginine decarboxylase proenzyme | **PF02675 — the AdoMetDC-derived type** | 134 aa | **No significant similarity found** |
| **GVF85Z4Z014** | **Q57764** PDAD_METJA, *Methanocaldococcus jannaschii* pyruvoyl-dependent arginine decarboxylase | PF01862 — the unrelated pyruvoyl family | 165 aa | **No significant similarity found** |

Neither is a marginal negative:

| | GVF587XS014 | GVF85Z4Z014 |
|---|---|---|
| sequences better than E 0.5 | **0** | **0** |
| HSPs gapped / successfully gapped | 42 / **0** | 103 / **0** |
| effective search space | 1.19 × 10⁹ | 2.02 × 10⁹ |

**Q9UWU1 is the query that matters.** Li et al. 2023 (10.1016/j.jbc.2023.105005) describe AdoMetDC
neofunctionalising into pyruvoyl-dependent ODC and ADC, and that is the PF02675 family. *G. chorda* already
carries an AdoMetDC domain in the fusion, so a locally derived pyruvoyl ADC was the live possibility. It is
not there.

## Where the *G. chorda* "no route to putrescine" claim now stands

| route | evidence | status |
|---|---|---|
| intact standalone ODC | p28: 5 decarboxylase-fold loci in the whole genome, all named; the only ODC-family one is A0A2V3IYX3 with **C360→R** | none |
| ODC half of the fusion | p9/p10: **K69→R** | dead on its own |
| PLP-type ADC | manual tblastn RID GAKU2FA3014 with the *G. gracilis* ADC: one 24 % hit over the shared PLP core only, **nothing in the ADC-specific regions** (query 398–469, 609–662) | none |
| pyruvoyl ADC, AdoMetDC-derived (PF02675) | **annotation: 0 proteins (p31). Genome: no tblastn hit (this file).** | none |
| pyruvoyl ADC, PvlArgDC family (PF01862) | **annotation: 0 proteins (p31). Genome: no tblastn hit (this file).** | none |
| second AdoMetDC-fold protein | p31: the fusion is *G. chorda*'s **only** PF01536 protein | none |
| arginase / agmatinase (ornithine from arginine) | p10 species inventory: none found | none |

Downstream of ADC the species does have agmatine iminohydrolase (A0A2V3IZE8) and a good NCPAH candidate
(A0A2V3J0L5, 57 % to *Arabidopsis* NLP1) — two enzymes with nothing to feed them.

**Every route checkable from sequence has now been checked and none is present.**

## Limits — state these in the paper

- Both queries are **archaeal proteins searched against a red alga**, and both are short. After BLAST's
  length adjustment the effective query lengths were only **39** and **66** residues, so the statistical
  power is genuinely limited. A diverged eukaryotic pyruvoyl ADC could in principle fall below detection.
- A profile search (HMMER against the PF02675 and PF01862 HMMs, or a PSI-BLAST) would be more sensitive
  than a single-sequence tblastn and is the obvious next step if a reviewer presses.
- The assembly is contig-level, and a gene in an assembly gap is invisible to any search of it.
- The honest sentence is **"no pyruvoyl-type arginine decarboxylase was detected"**, not "none exists".

## What this changes

`p31_pyruvoyl_adc.md` concluded "narrowed, not closed — no sensitive search has been done." That search has
now been done and is negative. The remaining caveat is query sensitivity, not absence of a search.

The *Gracilariopsis* metabolic-gap result is now as strong as sequence evidence can make it. The next step
is not another search — it is **measuring putrescine in *G. chorda***, which Hamana & Niitsu 2006 never did
(p32 §6), or the heterodimer structures (p33), which would explain how the species makes putrescine despite
having no intact enzyme.
