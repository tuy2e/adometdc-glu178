# Track B paper: what goes in, what goes to supplementary, what gets cut

Written 30 Nov 2026 from the result files. This is a proposal, not a decision — Marc gets the final say on
scope and journal.

You have 28 numbered analyses plus the q-series. A paper uses about twelve. The rest is either supplementary,
or a different paper, or work that answered a question and does not need reporting.

---

## 1. The claim the paper makes

**A decarboxylase domain, fused to a second enzyme from the same pathway, has repeatedly lost its catalytic
residues while keeping its fold — and in at least one species this coincides with no remaining route to the
pathway's product.**

Three parts, in order of how well they are supported:

| part | support | risk |
|---|---|---|
| The fusion is far more widespread than reported | very strong: 244 sequences, 162 organisms, 69 genera vs 2 in the literature | none; it is a count |
| The fused ODC half is degraded in red algae and not in the green lineage | strong: 7/7 vs 0/12, with a tree placing it as ≥2 independent events | denominator — 7 of the 23 cannot be scored (see §5) |
| *Gracilariopsis chorda* has no complete route to putrescine | strong after p28: five decarboxylase-fold genes in the whole genome, none an intact ODC, none an ADC | one hole: the pyruvoyl-type ADC was never searched |

**What the paper does NOT claim:** that the dead domain does anything. Four explanations were tested and all
four failed. That is reported as a result, not hidden.

---

## 2. Main-text figures

| fig | content | status | source |
|---|---|---|---|
| 1 | Distribution across eukaryotic supergroups; 2 genera in the literature vs 69 here | **done** | p10, p21d, p26 |
| 2 | Domain architecture, Pfam spans to scale; AdoMetDC-first vs the bacterial ODC-first order | **done** | p10, p22, p26 |
| 3 | ODC-half ML tree; red-algal fusions as a clade (UFBoot 98), *Percolomonas* outside | **done** | p21c, p26 |
| 4 | Heatmap of the 13 ODC functional residues across all fusions | **done** | p9, p21b, p26 |
| **5** | **Structure: a degraded ODC half superposed on human ODC, with the substituted catalytic residues marked** | **MISSING** | p9, p12, Marc's models |
| **6** | **The polyamine pathway in *G. chorda*, with each enzyme marked present or absent** | **MISSING** | p10_species_enzymes, p27, p28 |

**Figure 5 is the most important thing not yet made.** The headline is "keeps its fold, loses its chemistry,"
and right now that exists only as numbers in a table. One picture of a degraded domain laid over human ODC,
with K69→R and the other substitutions labelled, is the figure a reader will remember. Everything needed for it
already exists.

**Figure 6** turns the *Gracilariopsis* result from a paragraph into the second thing people remember: a
pathway diagram with a hole in it, and the two downstream enzymes sitting there with nothing feeding them.

---

## 3. Main-text results sections, in order

1. **The fusion is widespread.** The UniParc Pfam-feature search, the counts, the supergroup spread. → Fig 1, 2.
   *From p10, p21d, p22.*
2. **The fusions are real genes.** Junction-spanning transcripts in 9 species from independent sequencing
   projects; single continuous genomic loci; junction introns no larger than other introns in the same gene.
   → supplementary table of searches. *From p7/trackB_fusion_validation, p14, p25, and the two genome searches.*
3. **The ODC half is degraded in red algae and intact in the green lineage.** 7/7 vs 0/12; the domain stays
   near full length with its fold, the catalytic residues do not. → Fig 4, Fig 5.
   *From p9, p10, p21b.*
4. **This happened at least twice.** The tree; *Percolomonas* outside the red-algal clade. → Fig 3.
   *From p21c.* **Strengthened by the AU test once it runs.**
5. **Why the domain is kept is unexplained.** Redundancy, elevated constraint, and interface preservation all
   tested against lineage-matched controls; all three fail. → one small panel or supplementary.
   *From p12, p19, p20.*
6. **One species has no route to putrescine.** → Fig 6. *From p10_species_enzymes, p27, p28.*

---

## 4. Supplementary

Tables: p12 per-protein, p13 dimer interfaces, p17 standalone-ODC classification, p18 pairwise dN/dS, p20
windows and confidence intervals, p22 census, p23 long-read and unmodelled checks, p25 BLAST archive with RIDs
and parameters, p27 congener and flank checks, p28 locus table.

**p24 belongs in Methods, not Results.** "No AlphaFold DB model out of 56 resolves the inter-domain geometry
(median PAE 27 Å)" is the reason the paper does not interpret domain arrangement. State it once as a limit on
what the models can support, and the omission stops looking like an oversight.

---

## 5. Cut, or a different paper

- **Track A in its entirety** — Glu178, the putrescine site, p8. Different question, different paper. Do not
  let it leak into this one.
- **p5, p6** — superseded by p10 and p17.
- **q1, q2** — different questions.
- **The *Adiantum* second fusion copy** — retracted 24 Nov. The TSA contig has no 100% home in that genome.
- **p24 questions 2–4** — cannot be answered from the available models; say so once and move on.

---

## 6. Open items, sorted by whether they block submission

### Blocking — a reviewer finding these first is fatal

| item | why it blocks | cost |
|---|---|---|
| *Vitrella* Fig 2 supplement 3 (Woo 2015) | may already show the fusion; novelty | free, 10 min |
| Lee 2018 *G. chorda* genome paper | the headline species' own genome paper, unread | interlibrary loan |
| Guo 2026 *Pyropia*: is *PyODC* the fusion or a standalone? | a working fused ODC in a red alga would contradict §3 | interlibrary loan |
| PF02675 pyruvoyl-ADC search in *G. chorda* | the one named hole in the §6 result | one search |

### Strongly improves the paper

| item | what it buys |
|---|---|
| AU topology test | turns "at least two events" from a bootstrap reading into a tested statement |
| Ancestral sequence reconstruction | says whether the common ancestor was already degraded — a new result either way |
| The 7 unscorable fusions (Marc's GPU) | fixes the 0/12 denominator, which is the weakest number in the paper |
| Junction RNA for *Rhodosorus* | it is load-bearing and currently rests on a predicted intron |

### Write up as stated limitations

q3 intron percentiles; the spermidine synthase comparison; the three unscanned *Gracilaria* genomes; the
*Apatococcus* duplication; *Percolomonas* being transcriptome-only and therefore permanently circular;
*Pycnococcus* assembly independence; the *Adiantum* TSA contig's origin.

Every paper has a limitations paragraph. These belong in it, not in the work queue.

---

## 7. Suggested order

1. The *Vitrella* figure — free, and if it goes wrong the scope changes.
2. Request Lee 2018 and Guo 2026 from the library in one go.
3. The PF02675 search, and the *Rhodosorus* junction search.
4. The two IQ-TREE runs (AU test, ASR) — an evening, and both feed section 4.
5. Figures 5 and 6.
6. Methods. It is the longest and most mechanical section, every number in it already exists, and it can be
   written while waiting on the library.

Methods first among the writing, because it is the part that does not depend on how the open items resolve.

---

## 8. Journal, for Marc to decide

The genre is comparative genomics and molecular evolution with a structural component, reporting a pattern and
a clean negative rather than a mechanism. That is the same shape as Marc's HEPN paper in *JMB*, which ends by
saying its interpretation remains a hypothesis requiring experimental testing.

Natural homes: *Genome Biology and Evolution* fits the content most closely. *Journal of Molecular Evolution*
and *BMC Genomics* also fit. *JMB* is plausible given precedent in the lab. *MBE* would need the AU test and
the ancestral reconstruction at minimum, and probably the spermidine synthase comparison as well.
