# Four AlphaFold heterodimer jobs — AdoMetDC–ODC fusion project

Tui, 30 November 2026.

## The question all four are asking

An ODC active site is built **across the dimer interface**. Each of the two sites in a homodimer takes the
PLP Schiff-base lysine (**K69**) from one subunit and the catalytic cysteine (**C360**) from the other. In
human ODC 1D7K those two sit **8.5–8.7 Å apart, CA–CA, across chains**.

In several red algae we find a fusion protein and a standalone ODC in the same genome, each broken at a
*different* one of those two residues. Neither is an enzyme on its own. **If they heterodimerise, the two
of them could assemble one complete active site between them.**

Across 12 species in 4 classes the anti-correlation is perfect: wherever the fusion keeps C360 the
standalone has lost it (7/7), and wherever the fusion has lost C360 the standalone keeps it (5/5). That is
a strong hint, but it is still only sequence. **These four predictions are the actual test.**

## The jobs

Each file holds one line: `fusion_sequence:standalone_sequence`. The colon is the ColabFold chain break.
Paste the whole line into the query box.

| job | species | class / order | residues | fusion K69 / C360 | standalone K69 / C360 | why this one |
|---|---|---|---|---|---|---|
| **b** | *Gracilariopsis chorda* | Florideophyceae / Gracilariales | 1163 | **R lost** / C kept | K kept / **R lost** | The original case, and the best one. p28 found five decarboxylase-fold genes in this genome and no intact ODC among them — so this species appears to have no route to putrescine at all unless these two proteins pair. |
| **c** | *Porphyra umbilicalis* | Bangiophyceae / Bangiales | 1234 | **R lost** / C kept | K kept / **N lost** | Same complementary break in a different class. Costs one extra job and tests whether the arrangement is general rather than a one-species quirk. |
| **d** | *Pyropia yezoensis* | Bangiophyceae / Bangiales | 1654 | **R lost** / C kept | K kept / **N lost** | The pair you named in your email of 23 Nov; the size matches the figure you gave exactly. Sister to c, so not independent of it, but it is the best-annotated Bangiales genome. |
| **e** | *Delisea pulchra* | Florideophyceae / **Bonnemaisoniales** | 1293 | **R lost** / C kept | K kept / **R lost** | **New, and the one I would prioritise after b.** A second Florideophyceae *order*. Until this, the whole Florideophyceae case rested on *Gracilariopsis* alone. |

## What to measure when they come back

1. **ipTM**, and inter-chain **PAE** — whole chain, and restricted to the two ODC regions. The project's
   gate has been PAE ≤ 10 Å.
2. **The distance that matters: CA–CA from the standalone's K69 to the fusion's C360**, against 8.5–8.7 Å
   in human ODC 1D7K. This is the result. A confident interface that puts those two residues 25 Å apart
   would not support the hypothesis.
3. **The reciprocal distance** — the fusion's lost position facing the standalone's lost position. That
   should be the second, broken site.

## One partial result already

I ran job b myself on free Colab. It reached `model_4_seed_002` at **ipTM 0.848** (pTM 0.636, pLDDT 75.6)
before the runtime was recycled at ~4.5 h and the output files were lost. For comparison, the homodimer
control that passed our gate scored ipTM 0.88.

So the interface looks real — but **ipTM says the chains pair, not that they pair in the right
orientation**, and the structure needed for measurement (2) is gone. That number is a transcribed
screenshot, not a reproducible result, and is recorded as such in `p40_colab_b_interrupted.md`.

Free Colab cannot finish these: b is the *smallest* of the four at 1163 residues and it exhausted the
GPU quota without completing.

## Settings used

`alphafold2_multimer_v3`, 3 recycles, templates off, `num_relax` 0, `save_all` off (the PAE is in the
small `*_scores_*.json`, so the large pickles are not needed). 4 seeds if compute allows; 1 seed is enough
to see whether a pair is worth hardening.

## Also enclosed

`p36_reciprocal_extension.md` — the analysis that produced job e, extending the reciprocal test to the
last five species on your list. It includes a correction: in *Gracilaria gracilis* and *Agarophyton
chilense* the fusion keeps **both** K69 and C360, so an earlier claim that the residues are "never
duplicated" was wrong and has been withdrawn.
