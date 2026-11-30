# Papers needed, with what each one is for

Compiled 30 Nov 2026 from `results/trackB_red_algal_pattern.md`, `results/trackB_fusion_validation.md`,
`results/p21a_literature.md` and `results/literature_query_log.tsv`.

**PMIDs and PMCIDs below are taken from those files and are reliable.** Where a title or journal is
marked *(verify)*, confirm it from the PMID before citing — do not copy it from here into a manuscript.

---

## TIER 1 — request these now; each can change what the paper claims

### 1. Guo et al. 2026 — *Pyropia yezoensis* polyamine pathway

| | |
|---|---|
| **PMID** | **42679707** |
| Journal | *Plant Physiology and Biochemistry* |
| Access | **Not open access** — interlibrary loan |
| Where it's recorded | `trackB_red_algal_pattern.md`, section "Literature: measured polyamine pathways in red algae" |

**What the abstract says:** ODC, ADC and N-carbamoylputrescine amidohydrolase transcripts rise during
conchospore development. The ODC inhibitor DFMO and siRNA silencing of *PyODC* both block development,
and putrescine partially rescues it. So the ODC route is functional and required in this red alga.

**Why it matters more than anything else on this list:** *Pyropia yezoensis* is **also one of our fusion
species** (A0ACC3CDY0). If the *PyODC* they silenced is the fusion gene, then a red alga has a working
fused ODC and the central claim needs rewriting.

**What to extract:** the accession or sequence used for *PyODC*. If none is given, the siRNA target
sequence or the qPCR primers — either can be mapped to the genome. A protein of roughly 400–470 aa is a
standalone ODC; roughly 1,000–1,100 aa with an AdoMetDC domain is the fusion (A0ACC3CDY0 is 1,072 aa).

---

### 2. Lee et al. 2018 — *Gracilariopsis chorda* draft genome

| | |
|---|---|
| **PMID** | **29688518** |
| Journal / title | *(verify from the PMID)* — a draft-genome paper for *G. chorda* |
| Access | **Not open access** — interlibrary loan |
| Where it's recorded | `trackB_fusion_validation.md`, organism-specific literature table: "not open access, not checked" |

**Why it matters:** this is the genome paper for the species the whole story is built around, and it has
never been read. Two risks: they may already have noticed the missing arginine decarboxylase, and they may
already have described the fusion.

**What to extract:** search the full text for polyamine, ornithine, arginine decarboxylase, ODC, AdoMetDC,
SAMDC, spermidine, putrescine, and fusion. If they noticed the pathway gap, cite them for it rather than
claiming it — that is a stronger position, not a weaker one.

---

### 3. Woo et al. 2015 — chromerid genomes — **FREE, do this one today**

| | |
|---|---|
| **PMCID** | **PMC4501334** |
| Journal | *eLife* |
| Access | **Open access** — no request needed |
| Where it's recorded | `trackB_fusion_validation.md`: *Vitrella* novelty marked **uncertain** |

**What you need:** **Figure 2 — figure supplement 3**, and its legend. The main text says chromerids share
polyamine synthesis with *Plasmodium* but does not mention a fusion. The figure supplement was never
looked at and may show the domain architecture.

**What to look for:** any protein drawn with both an AdoMetDC domain and an ODC / PLP-decarboxylase
domain. If it's there, *Vitrella* is already reported and gets cited instead of claimed.

This costs ten minutes and nothing else on the list is this cheap.

---

## TIER 2 — request in the same batch; lower risk

### 4. *Micractinium conductrix* genome, 2018

| | |
|---|---|
| **PMID** | **29178410** |
| Access | Not open access |
| Where recorded | `trackB_fusion_validation.md` |

A second *M. conductrix* genome paper from 2026 (PMC13543684) was checked and contains no polyamine terms.
This older one has not been. Same search terms as item 2.

### 5. *Micromonas* genomes, 2009

| | |
|---|---|
| **PMID** | **19359590** |
| Access | Not open access |
| Where recorded | `trackB_fusion_validation.md` |

*Micromonas* is the one fusion already reported in the literature (Green 2011), so this is about whether
the genome paper described it first. Lower priority for that reason, but it belongs in the batch.

---

## TIER 3 — probably not needed, but cheap to add to the same request

### 6. Hamana & Niitsu 2006 — polyamines across algal groups

| | |
|---|---|
| **PMID** | **17116972** |
| Where recorded | `trackB_red_algal_pattern.md`: "has no abstract in either database, and I could not read it" |

Covers cellular polyamines of Glaucophyta, Rhodophyta, Cryptophyta, Haptophyta and **Percolozoa**
(= Heterolobosea). That last group is *Percolomonas*. If this paper measured polyamines in a
heterolobosean, it is directly relevant to whether *Percolomonas* still makes putrescine — and nothing
else in the literature touches that.

### 7. García-Jiménez et al. 2009 — *Grateloupia imbricata* ODC

| | |
|---|---|
| **PMID** | **19524320** |
| Journal | *Journal of Plant Physiology* |
| Where recorded | `trackB_red_algal_pattern.md` |

Cloned a red-algal ODC, GenBank **FJ223132**, and states that ODC predominates in polyamine synthesis.
**You may not need the paper at all** — the FJ223132 record itself (free on NCBI, and item 3 in the Claude
Code queue) answers the question of whether it is standalone or fused. Request only if the record is
ambiguous.

### 8. Schweikert et al. 2014 — *Pyropia cinnamomea* enzyme activities

| | |
|---|---|
| **PMID** | **26988184** |
| Journal | *Journal of Phycology* |
| Where recorded | `trackB_red_algal_pattern.md` |

Both ADC and ODC activities measured with irreversible inhibitors; ADC rose under UV-B stress, ODC
correlated with putrescine under low stress. Useful for the discussion — direct evidence that red algae
run both routes — but it does not test any claim of ours.

---

## Already cited and already in hand — do not re-request

| paper | identifier | role in the paper |
|---|---|---|
| Green R, Hanfrey CC, Elliott KA, McCloskey DE, Wang X, Kanugula S, Pegg AE, Michael AJ (2011) *Mol Microbiol* 81(4):1109–1124 | PMID **21762220** | **The key prior art.** Reports the *Micromonas* fusion and a bacterial ODC–AdoMetDC fusion in *Streptomyces* sp. AA4. This is what narrows the novelty claim and must be cited prominently. |
| Li B, Liang J, Phillips MA, Michael AJ (2023) *J Biol Chem* 299(8):105005 | **PMC10407285** (open access) | **The precedent for fuse-and-decay.** Reports that fusion of *speD* and *speDC* produced a bifunctional enzyme, after which pyruvoyl formation and ODC activity were lost in part of the Lentisphaerota lineage. Cite as the precedent in a different enzyme family; your case is a second, independent instance in eukaryotes. Also the reason the pyruvoyl-ADC search still has to be run. |
| Fuell et al. 2010 | `fuell2010.pdf` in Downloads | ODC is an obligate homodimer; two active sites per dimer, each built across the interface |

**Check your Downloads folder before submitting any request.** There is a file called
`NIHMS325056-supplement-Supp_Fig_S1-S7.pdf` there — NIHMS numbers come from NIH-funded manuscripts, and
Green 2011 is NIH-funded, so that may already be Green 2011's supplementary figures. There are also
several unlabelled PDFs (`one.pdf`–`siete.pdf`, `uno.pdf`–`siete.pdf`, `2ndarticle.pdf`, `3rdarticle.pdf`,
`6tharticle.pdf`, `291037.pdf`) that should be identified before you pay for anything twice.

---

## How to submit

Connecticut College interlibrary loan takes a PMID directly. Submit **items 1, 2, 4, 5 and 6 as one
batch** — a single request session, five articles. Item 3 is free. Items 7 and 8 can wait.

Turnaround for journal articles is usually a few days, so getting the batch in now means the answers
arrive while the Claude Code queue and Marc's AlphaFold jobs are still running.

**If only one arrives, make it Guo 2026.** It is the only paper on this list that can contradict the
central claim.
