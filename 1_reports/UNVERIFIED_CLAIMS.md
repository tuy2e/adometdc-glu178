# Unverified claims in Track B — audit, 24 Nov 2026

Everything below is something asserted somewhere in this project that **has not been tested**, with the test
that would settle it. Compiled by reading the result files, not from memory. Ranked by how much damage it does
if it turns out wrong.

Two of these were found by auditing my own statements rather than the files; they are marked **[mine]**.

---

## Tier 1 — could break or pre-empt the headline

### 1. *Pyropia yezoensis*: is the working ODC in that paper the fusion or a standalone gene?

**The claim at risk:** "in red algae the fused ODC half is dead."

**Why it's a problem.** Guo et al. 2026 (*Plant Physiol Biochem*, PMID 42679707) show that in *P. yezoensis*
the ODC route is functional and required — DFMO and siRNA against *PyODC* block conchospore development, and
putrescine rescues it. *P. yezoensis* is **also one of our fusion species** (A0ACC3CDY0). If *PyODC* is the
fusion gene, a red alga has a working fused ODC and the pattern is not what we say it is.

`trackB_red_algal_pattern.md` records this honestly as "can't be told from the abstract, and the paper is not
open access" — and then nobody followed up.

**Test:** get the full text (interlibrary loan through Conn, or email the corresponding author). Find the
accession or sequence they used for *PyODC*. If they give one, BLAST it: a ~730 aa protein with an AdoMetDC
domain is the fusion; a ~430 aa protein is a standalone. If the paper gives primer sequences instead, those
can be mapped to the genome just as well.

**Possible outcomes.** Standalone → no problem, and we gain a nice line (this red alga keeps a working
standalone ODC alongside a dead fused one, same as *Galdieria* and *Rhodosorus*). Fusion → the claim needs
rewriting, and better to find that out now.

---

### 2. *Vitrella*: the one figure we never looked at

**The claim at risk:** novelty — that these fusions are unreported.

Woo et al. 2015 (eLife, PMC4501334) on chromerid genomes says in the text that chromerids share polyamine
synthesis with *Plasmodium*. `trackB_fusion_validation.md` marks *Vitrella* **"uncertain"** and says
"Fig. 2 supplement 3 not checked". That figure could show the domain architecture, i.e. the fusion, already
published.

**Test:** the paper is open access. Download Figure 2 — supplement 3 from the eLife page and look at it.
Ten minutes.

---

### 3. *Gracilariopsis chorda*: its genome paper was never read

**The claim at risk:** novelty for the species carrying the whole story.

Lee et al. 2018, the *G. chorda* draft genome (PMID 29688518). `trackB_fusion_validation.md`: "not open
access, not checked". This is the one species the paper is built around and we have not read its genome paper.

**Test:** interlibrary loan. Then search it for: polyamine, ornithine, decarboxylase, SAMDC, AdoMetDC, spermidine,
fusion. Also check whether they comment on the missing ADC — if they already noticed the gap, we cite them
rather than claim it.

---

### 4. *Rhodosorus marinus*: a degraded red alga resting on a predicted intron, no RNA checked

**The claim at risk:** that *Rhodosorus* has a fusion at all.

*Rhodosorus* is one of the degraded red algae doing real work in the argument. Its gene model has a **73 nt
predicted intron in the linker** — which is exactly the shape a gene-prediction merge of two neighbouring
genes takes. We now have junction transcript evidence for 9 species. *Rhodosorus* is not one of them.

The other fusions in the same situation — predicted linker intron, no RNA check — are **Myrmecia,
Micractinium, Prototheca, Apatococcus fuscideae (both copies), and Vitrella**. Seven in total. *Rhodosorus*
matters most because it is load-bearing.

**Test:** the same tblastn-against-TSA recipe used for the other nine, run per species. If TSA has nothing for
a species, check SRA for RNA-seq runs the way *Galdieria* was done.

---

## Tier 2 — holes a reviewer will find

### 5. *Gracilariopsis*: the pyruvoyl-type ADC was never searched for

**The claim at risk:** "*G. chorda* has no arginine decarboxylase at all."

The ADC search (RID GAKU2FA3014) used a **PLP-type** ADC query. Li et al. 2023 describe **pyruvoyl-type** ADCs
derived from AdoMetDC — a completely different protein family (PF02675) that a PLP-type query cannot find.
Both the p25 README and `p27_report.md` flag this as the remaining gap, and it has not been closed.

**Test:** tblastn a PF02675 pyruvoyl-ADC query against the *G. chorda* genome (NBIV01), same settings as the
other genome searches. Also worth a UniParc search `taxonomy_id:448386 AND feature_id:PF01862`.

### 6. The *Grateloupia* ODC accession was never looked up

`trackB_red_algal_pattern.md`: García-Jiménez 2009 cloned a red-algal ODC, GenBank **FJ223132**, and says
"ODC is predominant in the synthesis of polyamines". The file then says: "I did not check whether FJ223132 is
standalone or fused."

**Test:** open https://www.ncbi.nlm.nih.gov/nuccore/FJ223132 and read the length and the annotation. Two minutes.
Same risk shape as #1.

### 7. The q3 intron-percentile analysis was specified and never run

`trackB_fusion_validation.md` lists it as "Still to add ... (not yet run)":
- each junction intron against a random sample of 400 genes from the same genome annotation, to say whether it
  is an outlier for that genome rather than just for its own gene;
- for every species, any other ENA assemblies and UniProt proteomes, each scanned for the fusion versus separate
  AdoMetDC and ODC genes.

The second half is the stronger one — an independent assembly of the same species showing the same fusion is
good evidence, and it is what settled *Pycnococcus* today by accident.

**Test:** `scripts/q3_fusion_gene_models.py` already exists. Run it.

### 8. Three *Gracilaria* assemblies never scanned — one might rescue the dN/dS test

`p27_report.md`: *G. salicornia*, *G. parvispora* and *G. bursa-pastoris* are unannotated and "not searched",
with the note that they are *expected* to sit near 45 % like *G. gracilis* — expected, not checked. If any of
them is nearer, it becomes the congener that makes dN/dS possible for *Gracilariopsis*, which is currently
impossible.

**Test:** `scripts/p27_genome_scan.py` runs in about a minute per genome and the code already exists.

### 9. The two *Apatococcus fuscideae* fusions

`trackB_fusion_validation.md`: their linkers have near-identical intron structure (465/549 and 455/531 nt),
"which fits a duplicated real gene better than two independent merges, **but it has not been tested**."

**Test:** align the two genomic regions and their flanks. A real duplication shows synteny on both sides.

### 10. Two more genome papers behind paywalls, never read

- *Micractinium conductrix* 2018 genome, PMID 29178410
- *Micromonas* 2009 genomes paper, PMID 19359590 (the species where Green 2011 reported the fusion)

**Test:** interlibrary loan, search for the same terms as #3.

---

## Tier 3 — known limits that are stated in the files but easy to forget when writing

### 11. "Every red-algal fusion is degraded: 7 of 7" is 7 of 13

Six red-algal fusion sequences have no AlphaFold model, and five of those have no UniProt entry at all. Their
sites are sequence-read only. The honest denominator is 7 assessed out of 13 red-algal sequences.

### 12. Seven of the 23 cannot be scored at all

Six are green-lineage (*Myrmecia*, *Auxenochlorella* ×2, *Closterium*, *Prototheca*, *Apatococcus fuscideae*)
plus *Vitrella*. The "0 of 12 green-lineage degraded" headline is over a denominator that excludes them.
Blocked on GPU — this is one of the AlphaFold jobs for Marc.

### 13. *Percolomonas* can never be more than suggestive

Its only data is one transcriptome, which is also the source of its UniProt entry, so a TSA search is circular
by construction. A transcriptome shows presence, never absence.

### 14. **[mine]** I said *Pycnococcus* was confirmed in "two independent genome assemblies" — I did not check that

The two hits are `CAKZSG010000024.1` and `BNJQ01000011.1`. I asserted these are separate sequencing projects
without verifying it, and I did not check which of them the UniProt entry A0A830HJR7 was built from. If they
are the same data deposited twice, the independence argument is gone (though the "one continuous locus, not a
fragmented gene" conclusion still stands, because that was the actual question).

**Test:** look up both WGS projects on NCBI and compare BioProject IDs and submitters. Check which assembly
UniProt cites for A0A830HJR7.

### 15. **[mine]** p28 does not support anything in its current state

104 of 106 loci returned "UNASSIGNED", and the scan failed to re-find the two manual BLAST hits it was built
to explain — so it is less sensitive than the BLAST it was auditing, and "UNASSIGNED" from it carries no
information. No `p28_report.md` was written. Either rerun with a lower identity threshold and a check that the
positive controls are recovered, or drop it and rely on the manual genome search (RID GAHC05N6014) instead.
