# p31 item 9 — *Vitrella*: Woo et al. 2015, Figure 2 — figure supplement 3

**⚠ For Tui to look at herself.** This file describes what the figure shows. It does **not** record a
novelty verdict, as the queue instructs.

## Source

- Woo YH et al. 2015, "Chromerid genomes reveal the evolutionary path from photosynthetic algae to obligate
  intracellular parasites", *eLife* 4:e06974, doi 10.7554/eLife.06974 (open access, PMC4501334).
- Downloaded through the eLife API on 30 Nov 2026 to `data/p31_literature/`:
  - `elife-06974-fig2-figsupp3-v1.jpg`: the figure, 3,890 × 3,157 px, from the eLife IIIF server;
  - `elife_06974.json`: the full article record, including every legend;
  - `crop_polyamine_block14.png` and `crop_colour_key.png`: full-resolution crops of the two parts that matter.

## The legend, verbatim

> **Figure 2—figure supplement 3. Summary of metabolic pathways based on KEGG Assignments.**
> Schematic comparison of metabolism between *Chromera*, *Vitrella*, and selected species from Apicomplexa.
> Phyletic patterns for conservation of metabolic function are color-coded as shown in the panel on the right.
> A key for the abbreviations and the details of each enzymatic reaction are found in Appendix 2 and
> Figure 2—source data 1.

## What the figure shows

- It is a **metabolic pathway map** (metabolites as dots, reactions as coloured arrows) with 17 numbered blocks.
  A colour key on the right gives, for each arrow colour, which of six species have that reaction:
  *Cryptosporidium, Babesia, Plasmodium, Toxoplasma, Chromera, Vitrella*.
- **No protein is drawn anywhere in the figure, and no domains appear.** It shows reactions (enzyme
  activities from KEGG assignments), not gene or protein architecture. So the figure **cannot** show whether
  any protein carries both an AdoMetDC domain and an ODC/PLP-decarboxylase domain.
- **Block 14, "Polyamine"** (bottom centre) has three arrows: Orn → Put (the ODC step), Put → Spd and
  Spd → Spn. All three share one colour, a mid steel-blue. My reading of the key is that this colour is the row
  filled for **Plasmodium, Chromera and Vitrella** and empty for *Cryptosporidium, Babesia* and *Toxoplasma*.
  That matches the text, which says polyamine synthesis is shared between the chromerids and *Plasmodium*.
  The colours are close to other blues in the key (the Glu → Orn arrow is a lighter blue, and another row is a
  bright royal blue), so **please check this match yourself on the full-size image**.
- The AdoMetDC step (SAM → dcSAM) is **not drawn as its own arrow**. SAM appears only in the methionine cycle
  (block 13 area: SAM ↔ SAH ↔ Hcy ↔ Met). The only link toward spermidine is a thin black line from Spd to
  "Typthn" (trypanothione) in the Redox block.

## What the text says

The article text was searched for "ornithine decarboxylase", "adenosylmethionine decarboxylase", "AdoMetDC",
"ODC", "bifunctional", "spermidine" and "putrescine": **none occurs**. "polyamine" occurs three times:

1. "...loss of enzymes mediating polyamine biosynthesis in all lineages except *Plasmodium* (Figure 2B and
   Figure 2—figure supplement 3)."
2. In the Methods, as one of the pathway classes drawn in the network.
3. "...pathways shared between chromerids and a apicomplexan lineage: with *Plasmodium*, polyamine synthesis..."

## For Tui's judgement (no verdict recorded here)

- The figure shows *Vitrella* (and *Chromera*) with the ODC → spermidine → spermine reactions, sharing that
  pattern with *Plasmodium*. *Plasmodium*'s ODC activity is the known bifunctional AdoMetDC/ODC. But the
  figure and text never say whether the chromerid enzymes are fused or separate, and the figure **cannot**
  show it.
- On my reading, the figure neither shows nor rules out the *Vitrella* fusion A0A0G4EYD2. So it does not, by
  itself, make the *Vitrella* fusion "already reported". Whether "same pathway as *Plasmodium*" counts as prior
  description is your call.
- `results/trackB_fusion_validation.md`'s "Fig. 2 supplement 3 not checked" can now be answered with the
  points above. That file is not changed.

## Not done

- Appendix 2 and Figure 2—source data 1 (the per-reaction enzyme and gene list) were **not** downloaded. Source
  data 1 is the one file that might name the *Vitrella* gene IDs behind the ODC arrow. It is the next thing to
  look at if you want to know which gene they counted.
- No novelty verdict was recorded.
