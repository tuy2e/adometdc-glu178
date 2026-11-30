# p32: the five requested papers, read and checked

30 Nov 2026. PDFs obtained by Tui; all checks below done on the actual full texts, plus NCBI lookups
where a sequence had to be verified. *J Phycol* (Schweikert 2014, 10.1111/jpy.12166) was not obtained
and is not needed.

**Four of the four novelty risks are cleared. The one paper that could have contradicted the central
claim does not, for a reason nobody anticipated.**

---

## 1. Guo et al. 2026, *Pyropia yezoensis* — the threat is not real

**The paper:** 10.1016/j.plaphy.2026.111700. Silencing *PyODC* by siRNA arrests conchospore development;
the ODC inhibitor DFMO blocks polarization, meiosis and mitosis; exogenous putrescine partially rescues
the silenced phenotype. *P. yezoensis* is also one of our fusion species (A0ACC3CDY0, 1,072 aa), so if
*PyODC* were the fusion, a red alga would have a working fused ODC.

**The gene they used is named in the methods:** "the transcript level of the PyODC (**NCBI: KAK1862116.1**)
gene, with PyUBC (NCBI: FJ232910.1)".

**KAK1862116.1 is not an ornithine decarboxylase.**

| check | result |
|---|---|
| NCBI record | 576 aa, **"hypothetical protein I4F81_004692"**, *P. yezoensis* cultivar RZ, BioProject PRJNA589917 |
| only conserved domain NCBI assigns | **COG4301**, residues 199–575: "Uncharacterized protein, contains predicted **SAM-dependent methyltransferase** domain" |
| ODC PLP Schiff-base motif (`HPFYAVKCN`, human 62–73) | **absent**; `KCN` absent; `PFYAVK` absent |
| SAM-methyltransferase Motif I (E/DxGxGxG) | **present at residue 279**: `SSGPVNVIELGAGDGCKTVSLLRH` — textbook Rossmann-fold glycine-rich motif |
| Smith-Waterman vs human ODC P11926 (BLOSUM62, gaps 11/1) | **41**, against a self-score ceiling of 2423 — background noise, no homology |
| length vs our fusion | 576 aa vs A0ACC3CDY0's 1,072 aa — not the fusion either |

Sequence fetched directly from NCBI (not transcribed by hand) and re-checked; 576 residues, matching the
record.

**How the misassignment probably happened.** Their methods state: "Reference protein sequences of ODC,
ADC, CPA and AIH from ***Arabidopsis thaliana*** were used as query sequences to perform BLASTP search
against genomes of *Pyropia yezoensis*."

**Arabidopsis thaliana has no ornithine decarboxylase.** It is the standard textbook case of a plant that
makes putrescine only through the ADC route. NCBI protein, checked 30 Nov 2026:

| query | hits |
|---|---|
| "ornithine decarboxylase"[Protein Name] AND "Arabidopsis thaliana"[Organism] | **0** |
| "arginine decarboxylase"[Protein Name] AND "Arabidopsis thaliana"[Organism] | 3 |
| "ornithine decarboxylase"[Protein Name] AND "Oryza sativa"[Organism] | 1 |

So the "Arabidopsis ODC" used as the BLASTP query cannot have been an ODC, and the protein it retrieved
is a methyltransferase-family hypothetical protein.

**What this means for us.**

- **The claim is not contradicted.** Guo et al. do not demonstrate a working ODC enzyme in a red alga;
  they demonstrate that silencing one particular gene arrests development.
- **Their functional data still stands and is still interesting.** DFMO is ODC-specific, and it blocks
  development at three stages. Something with ODC activity is operating in *P. yezoensis*. It is simply
  not established to be KAK1862116.1.
- **It is almost certainly not our fusion either.** A0ACC3CDY0 has **R** where human ODC has the PLP
  lysine K69 (p29 alignment check), so the fusion lacks the residue the Schiff base requires, and DFMO
  acts on that chemistry.
- **Therefore *P. yezoensis* most likely has an unidentified standalone ODC** — which would make it the
  same pattern as *Galdieria* and *Rhodosorus*: a degraded fused ODC half alongside a working standalone
  enzyme. **This is a concrete, testable prediction and worth running** (search the *P. yezoensis* genome
  for a PLP-decarboxylase with K69 and C360 intact).

**How to write this.** Do not assert in print that their annotation is wrong. State what is checkable:
the gene reported as *PyODC* (KAK1862116.1) is annotated as a hypothetical protein whose only predicted
domain is a SAM-dependent methyltransferase, and it shows no detectable similarity to characterised
ornithine decarboxylases. Then note that the DFMO result nonetheless indicates ODC activity in this
species, from a gene not yet identified. That is accurate, useful, and not an accusation.

---

## 2. Lee et al. 2018, *Gracilariopsis chorda* genome — clean

10.1093/molbev/msy081. Full text searched for polyamine, putrescine, spermidine, ornithine decarboxylase,
AdoMetDC, SAMDC, S-adenosylmethionine decarboxylase: **zero matches.**

The paper is entirely about genome size, transposable elements and DNA methylation. **They did not
describe the fusion and did not notice the missing arginine decarboxylase.** Both findings remain ours.

---

## 3. Woo et al. 2015, chromerid genomes — *Vitrella* novelty cleared

10.7554/eLife.06974. The uncertainty was over **Figure 2—figure supplement 3**, never checked.

Its title, from the figure list on page 5: **"Summary of metabolic pathways based on KEGG Assignments."**
A KEGG pathway chart records which enzyme activities are present or absent; it has no way to represent
two activities carried on one polypeptide, so it cannot show a fusion.

Every polyamine mention in the paper:

- p. 28 (Appendix): the network represents "carbohydrate, energy, fatty acid, lipid, isoprene, steroid,
  amino acid, nucleotide, cofactor, **polyamine**, and redox metabolism (Figure 2—figure supplement 3)" —
  polyamine metabolism is one category in the chart.
- p. 31 (Appendix): "notable examples of pathways shared between chromerids and an apicomplexan lineage:
  with *Plasmodium*, **polyamine synthesis**" — a pathway-level statement.
- p. 302: loss of enzymes mediating polyamine metabolism in *Cryptosporidium*.

**No statement anywhere describes a fused or bifunctional AdoMetDC–ODC protein.** *Vitrella* is not
reported.

**Limitation, stated plainly:** the figure *image* is not embedded in this PDF (pages 28–32 are appendix
text referring to it). I verified the figure's title, its description in the appendix, and every
polyamine sentence in the paper — not the picture itself. If you want absolute certainty, the supplement
is a free download from the eLife page and takes two minutes to eyeball.

---

## 4. Arriola et al. 2018, *Micractinium conductrix* genome — clean

10.1111/tpj.13789. **Zero** matches for any polyamine term. The paper is about maltose excretion. Nothing
relevant. This one did not need requesting.

---

## 5. Worden et al. 2009, *Micromonas* genomes — clean, and informative

10.1126/science.1167222. **Zero** matches for any polyamine term.

So the *Micromonas* AdoMetDC–ODC fusion was **not** described in its own genome paper. **Green et al.
2011 was the first report**, which is what our novelty framing already assumes. Confirmed rather than
assumed.

---

## 6. Hamana & Niitsu 2006 — the most useful paper of the five

10.2323/jgam.52.235. Measured cellular polyamines by HPLC/GC-MS across Glaucophyta, Rhodophyta,
Cryptophyta, Haptophyta and **Percolozoa**. Table 1, read from the rendered page images, not from text
extraction. Units are **µmol/g wet weight**; "–" means not detected (< 0.005).

| species | relevance to us | Put | Spd | Spm |
|---|---|---|---|---|
| ***Galdieria sulphuraria*** IAM M-8 | degraded fused ODC half (M2YAF1) | **1.72** | 3.09 | 0.82 |
| ***Rhodosorus* sp.** MBIC 10854 | degraded fused ODC half (A0AAV8UZF7) | **0.27** | 0.15 | 0.30 |
| ***Percolomonas* sp.** NIES-1441 | degraded fused ODC half (A0A7S1KLJ4) | **0.04** | 0.26 | – |
| *Porphyra tenera* | degraded fused ODC half in the genus (A0A1X6PGY4) | 0.01 | 0.01 | 0.12 |
| ***Gracilariopsis*** / *Gracilaria* | **the species we claim has no route** | **not measured — absent from the table** |

**Three of the four species carrying a degraded fused ODC half are measured, and all three contain
putrescine.** That is exactly what our model predicts for them: *Galdieria* and *Rhodosorus* each keep a
working standalone ODC, so they should still make putrescine, and they do — *G. sulphuraria* has the
highest putrescine of any red alga in the table.

**And *Gracilariopsis* has never been measured.** No member of the Gracilariales appears anywhere in
Table 1. So the one species where we can find no complete route to putrescine is also the one species
where nobody has looked for the product.

This converts a weakness into a clean closing statement: the species where the pathway appears
incomplete is the species where the metabolite has never been assayed, and measuring putrescine in
*G. chorda* is the obvious next experiment. Marc can put that in the discussion, and it is a natural
hook for a collaborator on the chemistry side.

**Caveats to carry with the *Percolomonas* number:** the strain is marked non-axenic (unialgal but not
bacteria-free), and *E. coli* fed to the Heterolobosea cultures itself contains putrescine (0.32). The
authors did include a medium control — wheat-grain medium used for Percolatea showed no detectable
polyamines — which helps, but 0.04 µmol/g from a non-axenic culture is a weak number. Quote it as
"detected", not as a quantity.

---

## What changed

| claim | before | after |
|---|---|---|
| A working ODC exists in a red alga with a fusion (Guo 2026) | **the biggest threat to the paper** | **not demonstrated** — the gene reported is a predicted methyltransferase with no ODC homology |
| *Vitrella* fusion may already be published | uncertain | **not reported**; the figure is a KEGG pathway chart |
| *Gracilariopsis* pathway gap may already be published | unchecked | **not reported**; zero polyamine content in the genome paper |
| *Micromonas* fusion first reported by Green 2011 | assumed | **confirmed** |
| Red algae with degraded fusions still make putrescine | inferred from having standalone ODCs | **measured** for *Galdieria*, *Rhodosorus*, *Percolomonas* |
| Putrescine in *Gracilariopsis* | unknown | **still unknown, and now known to be unmeasured** — the experiment to propose |

## Still open

- Guo 2026's underlying question: which gene actually carries ODC activity in *P. yezoensis*. Searching
  that genome for a PLP-decarboxylase with K69 and C360 intact is a concrete next run.
- The *Vitrella* figure image itself, if absolute certainty is wanted (two minutes, free).

---

## 7. García-Jiménez et al. 2009, *Grateloupia imbricata* ODC — **FJ223132 is a standalone ODC**

10.1016/j.jplph.2009.04.018. Obtained after the six above (`sath.pdf`). This answers audit item 6 and
**closes item 3 of the Claude Code queue** — Claude Code does not need to look up FJ223132.

**The question:** `trackB_red_algal_pattern.md` said "I did not check whether FJ223132 is standalone or
fused." If it were fused, a red alga would have a working fused ODC.

**The answer, from the paper itself:**

> "The protein encoded by GiODC is predicted to have **420 amino acids** and a molecular weight of
> **45,974 Da**. The GiODC protein contains sequences for the characteristic **pyridoxal binding domain
> (E-value = 1e-52)** and the **C-terminal sheet domain (E-value = 4e-18)** of the pyridoxal-dependent
> decarboxylase."

| check | result |
|---|---|
| length | **420 aa** — standalone range (human ODC 461 aa); our red-algal fusions are 721–1,072 aa |
| domains reported | the two **ODC** domains only: PLP-binding (PF02784-type) and C-terminal sheet (PF00278-type) |
| AdoMetDC / SAMDC / bifunctional / fusion mentioned anywhere | **once in the whole paper, in the reference list** — never about this protein |
| gene structure | 1,370 bp coding region, a single 110 bp intron |
| alignment set | ODCs from *Chlamydomonas reinhardtii* (CAE46410), *Ostreococcus tauri* (CAL51811), *Nicotiana* and others, with the `PFYAVKCN` PLP motif visible in their Figure 1 |

**Not a fusion. A conventional standalone ODC.**

**Why this helps rather than just closing a loose end.** *Grateloupia imbricata* is **Florideophyceae —
the same class as *Gracilariopsis chorda***. So a close relative of our headline species has an ordinary,
functional, differentially expressed standalone ODC, with putrescine content tracking its expression.

That makes the *Gracilariopsis* result **more** striking, not less: within Florideophyceae, having a
working standalone ODC is the normal state, and *G. chorda* appears to have lost it while also carrying a
degraded fused copy. It is a within-class contrast rather than a lone oddity, and *Grateloupia* is the
natural comparison to name in the discussion.

### Running total of red algae with measured or demonstrated ODC function

| species | class | fused ODC half | standalone ODC | putrescine measured |
|---|---|---|---|---|
| *Galdieria sulphuraria* | Cyanidiophyceae | degraded | yes (11/13) | **1.72 µmol/g** (Hamana 2006) |
| *Rhodosorus marinus* | Stylonematophyceae | degraded | yes (13/13) | **0.27 µmol/g** (Hamana 2006) |
| *Grateloupia imbricata* | **Florideophyceae** | none known | **yes, 420 aa, FJ223132** | expression tracks putrescine (this paper) |
| *Porphyra umbilicalis* / *P. tenera* | Bangiophyceae | degraded | not assessed | 0.01 µmol/g (Hamana 2006) |
| ***Gracilariopsis chorda*** | **Florideophyceae** | **degraded** | **none — C360R** | **never measured** |
| *Percolomonas cosmopolitus* | (Heterolobosea) | degraded | probable (12/13) | 0.04 µmol/g, non-axenic (Hamana 2006) |

*G. chorda* is the only row with no working ODC of either kind — and the only one where the metabolite
has never been assayed.
