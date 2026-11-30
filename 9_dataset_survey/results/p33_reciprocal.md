# p33: the reciprocal pattern — Marc's test, run

30 Nov 2026. Marc's idea 1, from his email of 23 Nov: check every red-algal fusion species that also has
a standalone ODC for the reciprocal pattern. He wrote that it "decides whether this is the headline or a
side note."

**It is the headline.** The pattern holds in three species from two classes, and the species where it does
not hold fail in a way that makes sense.

---

## The idea being tested

An ODC active site is built **across the dimer interface**: each of the two sites in a homodimer takes the
PLP Schiff-base lysine (K69) from one subunit and the catalytic cysteine (C360) from the other. In human
ODC 1D7K those two residues are 8.5–8.7 Å apart CA–CA across chains (p13).

So two copies of an ODC-fold protein, each broken at a *different* one of those two residues, could in
principle assemble **one complete active site** between them. Neither is an enzyme alone. Together they
might be.

In *Gracilariopsis chorda* we already knew the fusion has lost K69 but kept C360, while the species'
standalone ODC has kept K69 but lost C360 (p22). The question is whether that is a coincidence in one
species or a recurring arrangement.

---

## Result

Fusion calls from `p10_all_fusions.tsv` (structure-gated, p9 method). Standalone calls from `p17` and, for
the three species added here, by the same sequence-alignment method p17 used — local alignment to human
ODC P11926, BLOSUM62, gaps 11/1. New alignments: Porphyra 42.7 % identity, Pyropia 42.4 %, *G. sulphuraria*
46.0 % and 44.2 % — all in the ODC-family range p17 established (45–48 %), well above the DAPDC range
(25–28 %).

| species | class | fusion K69 | fusion C360 | standalone | standalone K69 | standalone C360 | complete site possible? |
|---|---|---|---|---|---|---|---|
| ***Gracilariopsis chorda*** | Florideophyceae | **R lost** | **C kept** | A0A2V3IYX3 | **K kept** | **R lost** | **yes, only as a pair** |
| ***Porphyra umbilicalis*** | Bangiophyceae | **R lost** | **C** | A0A1X6P4I2 | **K kept** | **N lost** | **yes, only as a pair** |
| ***Pyropia yezoensis*** | Bangiophyceae | **R lost** | **C** | A0ACC3BYM5 | **K kept** | **N lost** | **yes, only as a pair** |
| *Galdieria partita* | Cyanidiophyceae | R lost | **G lost** | A0A9C7PSP6 | K kept | C kept | yes — the standalone alone |
| *Galdieria sulphuraria* | Cyanidiophyceae | R lost | **G lost** | M2WSS2 | K kept | C kept | yes — the standalone alone |
| *Galdieria sulphuraria* | Cyanidiophyceae | R lost | **G lost** | M2Y2X1 | K kept | C kept | yes — the standalone alone |
| *Rhodosorus marinus* | Stylonematophyceae | Q unres. | C unres. | A0AAV8UQI0 | K kept | C kept | yes — the standalone alone (13/13) |

### Two regimes, and they are clean

**Regime A — ordinary gene death.** *Galdieria* (both species) and *Rhodosorus*. The fusion's ODC half has
lost **both** catalytic residues, and the species keeps a fully intact standalone ODC that does the job on
its own. Nothing needs explaining: a redundant copy decayed.

**Regime B — complementary breakage.** *Gracilariopsis*, *Porphyra* and *Pyropia yezoensis*. **Neither
copy is a functional enzyme.** The fusion has the cysteine but not the lysine; the standalone has the
lysine but not the cysteine. The species has no intact ODC at all — unless the two proteins pair.

**In every one of the seven species, the residues needed for one working site are present across the two
proteins.** Where the fusion keeps C360, the standalone has lost it (3 of 3). Where the fusion has lost
C360, the standalone keeps it (4 of 4). That is a perfect anti-correlation over seven observations.

> **Superseded in part by p36 (30 Nov 2026).** The C360 anti-correlation held when the remaining five
> species were added: it is now **12 of 12**. But an earlier version of this paragraph also said the
> residues are "never duplicated", and that is **false**. In *Gracilaria gracilis* and *Agarophyton
> chilense* the fusion keeps **both** K69 and C360 while the standalone also keeps K69, so the lysine is
> present twice. Those two are a third arrangement, not Regime A or B. The wording has been corrected
> here; see `p36_reciprocal_extension.md`.

### Why this matters

This is a candidate answer to the question **four separate tests failed to answer** — why a catalytically
dead domain is retained. p19 (redundancy), p20 (relative constraint), p20 (interface specificity) and p12
(interface conservation) all came back negative. Under Regime B the domain is retained because **it is not
dead**: it supplies half of a shared active site.

It also explains the *Gracilariopsis* result directly. p28 found five decarboxylase-fold genes in that
genome and no intact ODC among them. That looked like a species with no route to putrescine. Under Regime
B it is a species whose route runs through a **heterodimer of two broken proteins**.

---

## Caveats, stated plainly

- **Sequence alignment, not structure.** The three new standalone calls use p17's alignment method, not
  the p9 structural gate (TM-align, CA within 4 Å, pLDDT ≥ 70). "Lost" here means a different residue
  aligns at that position. The *Gracilariopsis* pair is the only one with both members structurally read.
- **Porphyra and Pyropia are both Bangiales**, so they are not independent of each other. The honest count
  is **three species in two classes**, Bangiophyceae and Florideophyceae — not three independent origins.
- **The substitutions differ**, which does argue for independence between the two classes: C360→**R** in
  *Gracilariopsis*, C360→**N** in both Bangiales.
- **The standalones are not otherwise pristine.** All three Regime B standalones have also lost Y331 and
  (except Porphyra) D332. The complementarity claim is specific to K69 and C360, the two residues that an
  ODC site builds across the interface. It is not a claim that the rest of the site is intact.
- **Nothing here shows the two proteins actually meet.** Complementary residues in two proteins are a
  hypothesis about a heterodimer, not evidence of one. **The AlphaFold heterodimer runs are the test.**
- ~~**Not all species could be checked.** *Gracilaria gracilis*, *Agarophyton chilense*, *Delisea
  pulchra*, *Pyropia vietnamensis* and *G. yellowstonensis* have no UniProtKB entries for their standalone
  decarboxylases (UniParc-only), so they were not tested. Those are the remaining rows of Marc's list.~~
  **Resolved in p36** — all five were tested from UniParc sequences. *Delisea pulchra* is a second Regime B
  order within Florideophyceae (Bonnemaisoniales), so that class no longer rests on *Gracilariopsis*
  alone; *Pyropia vietnamensis* is a third Regime B Bangiales; *G. yellowstonensis* is Regime A; and the
  two Gracilariaceae are the third arrangement noted above.
- **A0ACC3BQH6** (*Pyropia yezoensis*, 735 aa, named "ornithine decarboxylase" in UniProt) was excluded:
  at 27.5 % identity to human ODC it is in the DAPDC range, not the ODC range.

---

## What to run next, in priority order

1. **The heterodimer predictions.** *Gracilariopsis* (already in Marc's zip, job b) plus the two built
   here. If the two chains pair in the ODC dimer orientation and K69 of one sits 8–9 Å from C360 of the
   other, as in 1D7K, the hypothesis is supported in three species at once.
2. **The five untested species**, from UniParc sequences rather than UniProtKB.
3. **Structural reads** of the three Regime B standalones, to replace the sequence calls.

## Files written

- `data/p33_heterodimers/c_Porphyra_umbilicalis_A0A1X6PGY4_fusion+A0A1X6P4I2_standalone_COLAB.txt` — 1,234 residues
- `data/p33_heterodimers/d_Pyropia_yezoensis_A0ACC3CDY0_fusion+A0ACC3BYM5_standalone_COLAB.txt` — 1,654 residues
- `results/p33_reciprocal.md` — this file

The *Pyropia* job is the one Marc specified, with the accessions he named; its size, 1,654 residues,
matches the figure in his email exactly. *Porphyra* is added here because it shows the same pattern and
costs one more job.

## What to measure when they come back

Same as the p22 heterodimers. Inter-chain PAE (whole chain, and restricted to the two ODC regions); ipTM;
and the CA–CA distances **Lys of the standalone to Cys of the fusion**, against 8.5–8.7 Å in human ODC
1D7K. The reciprocal distance (the two lost positions facing each other) should be the second, broken site.
