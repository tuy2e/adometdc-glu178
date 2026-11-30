# p35: transcript evidence across the *Rhodosorus marinus* fusion junction

Run by hand 30 Nov 2026. This completes the one item from `1_reports/CLAUDE_CODE_QUEUE.md` that mattered
most and that the automated attempt could not finish.

## Why this was the priority

*Rhodosorus marinus* (A0AAV8UZF7) is one of the degraded red-algal fusions carrying the paper's central
claim. Its gene model is genome-derived with **five exons and a predicted 73 nt intron inside the linker**
(`trackB_fusion_validation.md`). A predicted intron between two domains is exactly what a gene-prediction
merge of two neighbouring genes looks like, so until now the protein's existence as one gene rested on an
annotation guess.

## Method

tblastn, NCBI web form, database **Transcriptome Shotgun Assembly (TSA)**, Organism filter, web defaults.
Query: the p14-recipe junction query built by `scripts/p31_junction_rna.py`, 244 aa = last 60 of the
AdoMetDC Pfam match (1–60), the whole linker (61–184), first 60 of the PLP match (185–244).

**A hit only counts if one transcript spans the whole query in a single HSP.** Partial hits to one domain
prove nothing: the species has both enzymes separately.

### Control — PASSED

| | |
|---|---|
| RID | **GVFJGGYZ014** |
| query | CONTROL_A0A1Y1HLG4, *Klebsormidium nitens* junction, 225 aa |
| organism | *Klebsormidium* |
| result | **JO257453.1** (81 %, 5e-118), **GBSO01022698.1** (81 %, 1e-114), **GFXY01006605.1** (62 %, 2e-79), plus a partial GFXY01006606.1 |

The same three transcripts from three separate BioProjects recovered on 23 Nov (RID G9RH0YUR014). The
pipeline and database are working, so a negative for *Rhodosorus* would have meant something, and the
positive below is interpretable.

## Result — POSITIVE

**RID GVFM5VAZ014.** Organism *Rhodosorus*. Seven hits, all *Rhodosorus marinus*.

| transcript | project | query range | identity | gaps | E |
|---|---|---|---|---|---|
| **HBHW01020280.1** | MMETSP0011 | **1–244, complete** | **93 %** (227/244) | **0** | 2e-150 |
| **HBHW01020282.1** | MMETSP0011 | **1–244, complete** | **93 %** | **0** | 3e-148 |
| **HBHW01020279.1** | MMETSP0011 | **1–244, complete** | **93 %** | **0** | 6e-148 |
| HBHW01020283.1 | MMETSP0011 | 1–139 (two-HSP hit) | 96 % | 0 | 3e-118 |
| HBHW01020284.1 | MMETSP0011 | 1–139 | 96 % | 0 | 3e-118 |
| HBEK01023438.1 | **MMETSP0315** | 17–156 | 94 % | 0 | 2e-90 |
| HBEK01023436.1 | MMETSP0315 | partial | 67 % | — | 1e-10 |

**Three transcripts carry the entire 244-residue junction in one continuous, ungapped alignment.** The
transcribed RNA reads straight through the AdoMetDC domain, the whole linker and into the PLP domain with
no break. The predicted 73 nt intron is spliced out in the mature message, exactly as the gene model says.

### Is it independent of the gene model?

**Yes.** A0AAV8UZF7 comes from a **genome** annotation (5 exons). These are **transcriptome** assemblies
from the MMETSP programme — different data, different method. This is not the circularity that makes the
*Percolomonas* evidence worthless (where the UniProt entry derives from the only transcriptome that exists).

Supporting that: the identity is **93 %, not 100 %**. If the transcripts were the source of the protein the
match would be exact. A 93 % protein-level match with no gaps across 244 residues is the same gene from a
different isolate or assembly.

### The second project, stated precisely

HBEK01023438.1 (MMETSP0315) covers query **17–156**. That crosses the AdoMetDC→linker boundary at residue
60, but the transcript is only 422 nt and the alignment runs to its last base, so the assembly ends inside
the linker and never reaches the PLP domain at 185. **It supports the junction but does not independently
confirm the full-length one.** Full-junction coverage comes from MMETSP0011 alone, in three separate
transcripts.

## What this changes

- **`trackB_fusion_validation.md` lists *Rhodosorus* in the "weaker group: relies on a predicted intron in
  the linker" (10 of 19).** It can now move to the group with transcript evidence across the junction.
- Species with junction-spanning transcript evidence rises from 9 to **10**: *Klebsormidium*, *Ceratopteris*,
  *Chloropicon*, *Gracilariopsis*, *Tetraselmis*, *Adiantum*, *Auxenochlorella*, *Galdieria*, *Pycnococcus*,
  and now **Rhodosorus**.
- Three of the four red-algal fusions carrying the degradation claim now have transcript evidence
  (*Galdieria*, *Gracilariopsis*, *Rhodosorus*). *Percolomonas* remains permanently circular.
- The remaining six species on the queue's item 1 (*Myrmecia*, *Micractinium*, *Prototheca*, *Apatococcus*
  ×2, *Vitrella*) are all green-lineage or alveolate and none is load-bearing. Their queries are in
  `data/p31_blast/p31_junction_queries.fasta` if wanted.

## Why the automated run failed, for the methods record

`scripts/p31_junction_rna.py` submitted the same control through the NCBI URL API as RID GVBVBTKD016 and
polled it 61 times over 60 minutes, receiving `Status=WAITING` every time. It then stopped without writing
a results table, which is the correct behaviour under the control rule. The identical search through the
web form returned in minutes. NCBI deprioritises automated submissions relative to interactive ones; the
search itself was never the problem.
