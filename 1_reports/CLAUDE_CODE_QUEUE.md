# Queue: the audit items Claude Code can run

Source list: `1_reports/UNVERIFIED_CLAIMS.md` (15 items, 24 Nov 2026).

Of those 15: **9 are runnable here**, 4 need library access to paywalled papers, 1 needs a human to look
at a figure, and 1 (p28) is already fixed. This file covers the 9.

Work through them **in order**. Each writes its own report, so stopping part-way still leaves usable work.

---

## Rules that apply to every item

1. **Every search needs a positive control, and the control is checked before the result is written.**
   p28's first run produced 104 "UNASSIGNED" loci that meant nothing, because its search was less
   sensitive than the BLAST it was auditing and nobody checked. If a control fails, **stop, write what
   failed and why, and do not write a results table.** A report that looks like an answer but isn't is
   worse than no report.
2. **A negative result only counts if the method was shown to find a positive.** "Not found" with no
   demonstrated sensitivity is not evidence of absence — say so explicitly in the report.
3. **Do not modify existing result files.** Write new `p31_*` files. If something you find contradicts
   an existing file, note the contradiction in your report and flag it; don't silently edit.
4. **NCBI rate limits.** Use the BLAST URL API, one search submitted at a time, poll no more often than
   every 60 s, and include a contact email in the requests. Expect the whole queue to take over an hour.
   Save every RID — NCBI deletes results after about 36 hours, and the saved files become the only copy.
   Put raw downloads in `9_dataset_survey/data/p31_blast/`.
5. **Say what you did not do.** If an item can't be completed, write the report anyway stating how far
   you got and what blocked it.

---

## 1. Junction transcript evidence for the seven fusions that have none

**Why:** seven of the 23 fusions rest on a *predicted* intron in the linker, which is exactly the shape a
gene-prediction merge of two neighbouring genes takes. *Rhodosorus* matters most — it is one of the
degraded red algae the paper's main claim depends on.

**Species:** *Rhodosorus marinus*, *Myrmecia bisecta*, *Micractinium conductrix*, *Prototheca wickerhamii*,
*Apatococcus fuscideae* (both copies), *Vitrella brassicaformis*.

**Method:** build a junction query for each by the p14 recipe — last 60 residues of the AdoMetDC Pfam
match, the whole linker, first 60 residues of the PLP-decarboxylase match. Sequences are in the UniParc
cache at `data/p10/uniparc__feature_id_PF01536_*.json`; Pfam spans are in `results/p10_all_fusions.tsv`.
tblastn each against TSA filtered to the genus. Where TSA has nothing for the species, check SRA for
RNA-seq runs and search one run from a BioProject that is **not** the genome project.

**A hit only counts** if one subject sequence aligns across the junction in a single HSP. Partial hits to
one domain prove nothing — every one of these species has both enzymes separately.

**Control:** run the *Klebsormidium* query (`data/p22_tblastn_queries/`) the same way first. It is known
to return three full-length transcripts from three separate projects. If it doesn't, the pipeline is
wrong — stop.

**Writes:** `results/p31_junction_rna.md`, plus raw results in `data/p31_blast/`.

---

## 2. Pyruvoyl-type arginine decarboxylase in *Gracilariopsis chorda*

**Why:** the paper says *G. chorda* has no route to putrescine. The ADC search done so far used a
**PLP-type** query (RID GAKU2FA3014). Li et al. 2023 describe **pyruvoyl-type** ADCs derived from
AdoMetDC — a different family (PF02675 / PF01862) that a PLP-type query cannot find. This is the one
named hole in that claim.

**Method:** (a) UniParc search `taxonomy_id:448386 AND feature_id:PF01862`, and the same for PF02675;
(b) tblastn a pyruvoyl-ADC reference against the *G. chorda* genome NBIV01 using
`scripts/p27_genome_scan.py`, whose six-frame scanner already works and is validated.

**Control:** `p27_genome_scan.py` must recover the fusion A0A2V3IZY9 on NBIV01000020.1 at 100 % before
any negative is reported. It did in p28; confirm it still does.

**Writes:** `results/p31_pyruvoyl_adc.md`.

---

## 3. ~~GenBank FJ223132 — is the *Grateloupia* ODC standalone or fused?~~ **DONE — SKIP**

**Answered 30 Nov 2026 from the paper itself** (García-Jiménez et al. 2009, 10.1016/j.jplph.2009.04.018).
GiODC is **420 aa, 45,974 Da**, with only the two ODC domains (PLP-binding, E = 1e-52; C-terminal sheet,
E = 4e-18). No AdoMetDC domain. **It is a standalone ODC, not a fusion.** See
`results/p32_literature_check.md` §7. **Do not run this item.**

<details><summary>original item, for the record</summary>

### GenBank FJ223132 — is the *Grateloupia* ODC standalone or fused?

**Why:** García-Jiménez 2009 cloned a red-algal ODC and reported that ODC is the predominant route to
polyamines in that alga. `trackB_red_algal_pattern.md` says plainly: "I did not check whether FJ223132 is
standalone or fused." If it is a fusion, a red alga has a working fused ODC and the main claim needs
rewriting.

**Method:** NCBI efetch FJ223132. Read the length, the annotation, and the translated product. Then
check the protein for an AdoMetDC domain: a standalone ODC is roughly 400–470 aa, a fusion roughly
700–1100 aa with PF01536 present.

**Writes:** `results/p31_fj223132.md`. Two minutes of work; do it first if anything is blocking.

</details>

---

## 4. q3: junction introns against a genome-wide background

**Why:** `scripts/q3_fusion_gene_models.py` was written on 17 Nov and **never run**.
`trackB_fusion_validation.md` lists it as "Still to add … (not yet run)".

**Two parts:** each junction intron compared against a random sample of 400 genes from the same genome
annotation (is it an outlier for that genome, not just for its own gene); and for every species, any
other ENA assemblies and UniProt proteomes scanned for the fusion versus separate genes.

**The second part is the stronger one** — an independent assembly of the same species showing the same
fusion is good evidence, and that is what settled *Pycnococcus* by accident on 24 Nov.

**Method:** run the script. If it fails, fix it and say what was wrong.

**Writes:** whatever the script writes, plus `results/p31_q3_notes.md` on what it showed and any fixes.

---

## 5. Three unannotated *Gracilaria* genomes

**Why:** dN/dS for *Gracilariopsis* is currently impossible — the only congener is 99.6 % identical, below
the divergence floor. `p27_report.md` says *G. salicornia*, *G. parvispora* and *G. bursa-pastoris* are
"expected to sit near 45 %" — expected, not checked. If one sits nearer, it becomes the congener that
makes the test possible.

**Accessions:** GCA_049174655.1, GCA_042902725.1, GCA_990207023.

**Method:** download each, scan with `scripts/p27_genome_scan.py` using A0A2V3IZY9 as the query, report
the best protein-level identity per genome.

**Control:** the scanner's 5-mer seeding is only sensitive above about 50 % identity (stated in its
docstring). So a negative here means "not above ~50 %", not "absent" — say exactly that. Confirm the
positive control on NBIV01 first.

**Writes:** `results/p31_gracilaria_genomes.md`.

---

## 6. The two *Apatococcus fuscideae* fusions

**Why:** `trackB_fusion_validation.md`: their linkers have near-identical intron structure (465/549 and
455/531 nt), "which fits a duplicated real gene better than two independent merges, **but it has not been
tested**."

**Method:** pull the genomic regions and flanks for A0AAW1T1C3 and A0AAW1STH3 from ENA (cached CDS joins
are in `data/ena/`), align them, and check for synteny on both sides. A real duplication shows shared
flanking sequence; two independent merges do not.

**Note:** A0AAW1STH3 is a partial gene at a contig end, so one flank may be missing. Say so if it is.

**Writes:** `results/p31_apatococcus.md`.

---

## 7. *Pycnococcus*: are the two genome assemblies independent?

**Why:** on 24 Nov the *Pycnococcus* junction was found at 100 % in two assemblies, CAKZSG010000024.1 and
BNJQ01000011.1, and this was reported as confirmation from "two independent genome assemblies." **That
independence was never checked.** If they are the same data deposited twice, the argument is gone — though
the separate conclusion, that the junction sits in one continuous locus rather than a fragmented gene,
stands either way.

**Method:** NCBI Datasets for both WGS projects — BioProject IDs, submitters, dates, sequencing platform.
Then check which assembly UniProt built A0A830HJR7 from.

**Writes:** `results/p31_pycnococcus.md`.

---

## 8. Where the *Adiantum* TSA contig actually comes from

**Why:** GLJD01021603.1 was claimed on 23 Nov as a second *Adiantum* fusion copy, then retracted. Follow-up
blastn showed it hits the *A. capillus-veneris* genome at **82.6 %** across its full length, at the same
locus as the known fusion, and that its single best match in all of nt is that same gene. So it is neither
a chimera nor a bacterial contaminant — but it is also not a second copy, because a real one would match
at ~100 %.

**Two possibilities left:** the TSA project is a different fern (mislabelled or cross-contaminated), or it
is a real paralogue missing from the genome assembly.

**Method:** take 3–4 unrelated contigs from the same TSA project GLJD01 (e.g. GLJD01000100.1,
GLJD01005000.1, GLJD01015000.1) and blastn each against the *A. capillus-veneris* WGS genome. If they come
back at ~99–100 %, the project really is that species and this contig is the odd one out. If they come
back at ~82 % too, the whole project is a different organism. Also read the TSA record's organism, isolate
and BioProject fields.

**Writes:** `results/p31_adiantum_contig.md`.

---

## 9. ~~*Vitrella*: Woo 2015 figure supplement~~ **LARGELY DONE — optional**

**Checked 30 Nov 2026.** Figure 2—figure supplement 3 is titled "Summary of metabolic pathways based on
KEGG Assignments" — a presence/absence chart that cannot represent a domain fusion. Every polyamine
sentence in the paper is pathway-level; none describes a fused or bifunctional protein. See
`results/p32_literature_check.md` §3. The only thing not done is viewing the figure image itself, which
is not embedded in the PDF. **Low priority; run only if you want that last check.**

<details><summary>original item, for the record</summary>

### *Vitrella*: Woo 2015 figure supplement

**Why:** `trackB_fusion_validation.md` marks *Vitrella* novelty as **uncertain** and says
"Fig. 2 supplement 3 not checked". That figure may already show the fusion.

**Method:** the paper is open access (eLife, PMC4501334). Download Figure 2 — supplement 3 and the
figure legend, save them to `data/p31_literature/`, and describe what the figure shows — specifically
whether any protein is drawn with both an AdoMetDC and an ODC/PLP-decarboxylase domain.

**Then stop and flag it for Tui to look at herself.** Do not record a novelty verdict from an image
on your own; report what you see and let her confirm.

**Writes:** `results/p31_vitrella_figure.md`.

</details>

---

## Not in this queue, and why

| item | why not |
|---|---|
| Guo 2026 *Pyropia* — is *PyODC* the fusion? | **DONE 30 Nov** — it is neither; KAK1862116.1 is a predicted methyltransferase (p32 §1) |
| Lee 2018 *G. chorda* genome paper | **DONE 30 Nov** — zero polyamine content (p32 §2) |
| Micractinium 2018 genome paper | **DONE 30 Nov** — zero polyamine content (p32 §4) |
| Micromonas 2009 genomes paper | **DONE 30 Nov** — zero polyamine content; Green 2011 was first (p32 §5) |
| The 7 unscorable fusions | needs GPU; sent to Marc's cluster 30 Nov |
| p28 unassigned loci | fixed and rerun 24 Nov |
| "7 of 7 red algal" denominator | a writing decision, not a run |
| *Percolomonas* circularity | permanent limitation, goes in the discussion |

---

## Final step

When the queue is done (or stops), write `results/p31_summary.md`: one line per item saying what was
found, whether a control passed, and which existing claim in the repo it supports, weakens or contradicts.
List contradictions first.
