# p36: the reciprocal test, extended to the last five species

30 Nov 2026. p33 tested Marc's idea 1 on seven species and closed with a caveat: five more species
(*Gracilaria gracilis*, *Agarophyton chilense*, *Delisea pulchra*, *Pyropia vietnamensis*,
*Galdieria yellowstonensis*) had no UniProtKB entry for their standalone decarboxylase and were left out.
Those were "the remaining rows of Marc's list". **All five are now done.**

Two things came out of it. One strengthens the headline. One contradicts a sentence in p33 that has to be
corrected.

---

## Result

| species | class / order | fusion | fusion K69 | fusion C360 | standalone | % id | standalone K69 | standalone C360 | regime |
|---|---|---|---|---|---|---|---|---|---|
| *Gracilaria gracilis* | Florideophyceae / Gracilariales | UPI00403B59D6 | **K kept** | **C kept** | UPI00403B51E9 | 41.0 | K kept | **L lost** | **C — new** |
| *Agarophyton chilense* | Florideophyceae / Gracilariales | UPI00403BC8E0 | **K kept** | **C kept** | UPI00403BE661 | 38.4 | K kept | **L lost** | **C — new** |
| ***Delisea pulchra*** | Florideophyceae / **Bonnemaisoniales** | UPI00417AE514 | **R lost** | **C kept** | UPI0041795210 | 36.7 | **K kept** | **R lost** | **B** |
| ***Pyropia vietnamensis*** | Bangiophyceae / Bangiales | UPI003E63B0D5 | **R lost** | **C kept** | UPI003E6498BC | 40.1 | **K kept** | **N lost** | **B** |
| *Galdieria yellowstonensis* | Cyanidiophyceae | A0AAV9I966 | R lost | **G lost** | UPI002B3F5AB6 | 44.2 | K kept | C kept | A |

*Galdieria yellowstonensis* has a second standalone, UPI002B368A9E (44.5 % id), also K kept / C kept.

---

## 1. The gain: Florideophyceae no longer rests on *Gracilariopsis*

This was the point of running it. p33's honest count was **three species in two classes**, and within
Florideophyceae the entire case was *Gracilariopsis chorda* — one species, one order.

***Delisea pulchra* is a second Florideophyceae order.** Bonnemaisoniales, not Gracilariales. Its fusion
has lost the lysine and kept the cysteine; its standalone has kept the lysine and lost the cysteine.
Neither protein is an ODC by itself. Together they carry exactly one complete set of the two residues an
ODC site builds across the dimer interface.

Regime B now stands at **five species**: *Gracilariopsis chorda*, *Delisea pulchra* (Florideophyceae, two
different orders), and *Porphyra umbilicalis*, *Pyropia yezoensis*, *Pyropia vietnamensis* (Bangiales).
The three Bangiales are not independent of each other, so the defensible count is now **two independent
orders in Florideophyceae plus one in Bangiophyceae — three independent occurrences in two classes**,
where p33 could claim two.

The substitutions are not all the same, which is the argument that these are separate events rather than
one inherited break: C360→**L** in Gracilariaceae, C360→**R** in *Gracilariopsis* and *Delisea*,
C360→**N** in all three Bangiales. Note that *Gracilariopsis* and *Delisea* share C360→R despite sitting
in different orders — that is a weaker pair than the Bangiales/Florideophyceae contrast, and it should be
stated that way rather than counted as three fully distinct substitutions.

## 2. The anti-correlation is now 12 for 12

Across every species tested in p33 and here:

- fusion keeps C360 → standalone has lost it: **7 of 7**
- fusion has lost C360 → standalone keeps it: **5 of 5**

Twelve species, four classes, no exceptions. Whatever else is true, the two copies are never both
carrying the catalytic cysteine and never both missing it.

## 3. The correction: K69 *is* duplicated, in two species

p33 line 56 says:

> "In every one of the seven species, exactly the residues needed for one working site are present across
> the two proteins, and never duplicated."

**The "never duplicated" half of that is now false.** In *Gracilaria gracilis* and *Agarophyton chilense*
the fusion keeps **both** K69 and C360, and the standalone also keeps K69. The lysine is present twice.

These two are a new arrangement, neither A nor B — call it **regime C: the fusion retains both interface
residues and the standalone is the decaying copy.** That is the reverse of the assumption the project has
been running on, and it bears directly on the "why is a catalytically dead domain retained" question,
because in Gracilariaceae the fusion's ODC half may not be dead.

**It does not follow that these fusions are functional enzymes**, and the report should not say they are.
Counting all twelve readable sites, the Gracilariaceae fusions retain 6/12 (*Gracilaria*) and 5/12
(*Agarophyton*) — they keep K69, C360 and part of the N-terminal core but have lost E274, P275, R277, Y331
and D332. The claim is narrow: they retain the two residues that build the site across the interface, so
they do not need a partner to supply one. For contrast, the *Delisea* fusion retains 2/12.

*Gracilaria* and *Agarophyton* are both Gracilariaceae and were until recently the same genus, so this is
effectively **one observation in one family**, not two.

---

## Method, and why the numbers look different from p33

Standalones: Smith-Waterman local alignment to human ODC P11926, BLOSUM62, gaps 11/1 — p17's method, the
same one p33 used. Each candidate is also scored against *E. coli* DAPDC P00861 to separate the families.

Fusions: scored the same way at full length, and for the two that appear in p10's own ODC alignment
(*Pyropia vietnamensis*, *Galdieria yellowstonensis*) read directly off that alignment's columns instead.
*Gracilaria gracilis* was read **both** ways and the two agree on K69 and C360.

**Percent identity here is computed over the gapped local-alignment length, so it runs roughly five points
below the figures quoted in p33** (this method gives *Porphyra* A0A1X6P4I2 37.3 %, where p33 reports
42.7 % for the same protein). The calls are unaffected; only the scale differs. What matters is the
separation, which is clean on either scale: ODC-family candidates score 36.7–44.5 % against human ODC and
21–25 % against DAPDC, while the DAPDC-family proteins in the same genomes invert that.

### Controls

- Human ODC against itself: 13/13 sites read correctly.
- *T. brucei* ODC P07805, a functional ODC: 13/13, 67.5 % id.
- *E. coli* DAPDC P00861: correctly separated into the DAPDC family.
- **Reproduces p33's published calls exactly.** Run blind against the two standalones already in p33,
  this method returns A0A1X6P4I2 = K kept / N lost and A0ACC3BYM5 = K kept / N lost — both as published.
  Fusions A0A1X6PGY4 and A0ACC3CDY0 return R lost / C kept, also as published.
- The *Galdieria yellowstonensis* fusion read off the p10 alignment matches the independent call already
  in `p10_all_fusions.tsv` (K69 → R lost, C360 → G) at every site where that file resolves one.

### A trap in `p10_odc_alignment.fasta`, for whoever uses it next

The rows in that alignment are **domain slices of unequal extent**, and the human reference row covers only
residues 40–387 of P11926 (so Y389 cannot be read from it at all). A dash in a row can mean "this row's
slice never reached here", not "the residue was lost". The *T. brucei* ODC row stops at column 473 of 1045
and so reads as a gap at C360 — a protein that unquestionably has the catalytic cysteine. Any script
reading sites off that file has to check each row's covered span first. The first version of this analysis
got this wrong and briefly reported *T. brucei* as having lost C360.

### Caveats

- Sequence alignment, not structure. "Lost" means a different residue aligns at that position. None of
  these five pairs has been through the p9 structural gate.
- Complementary residues in two proteins remain a hypothesis about a heterodimer, not evidence of one.
  The AlphaFold heterodimer runs are still the test.
- *Delisea pulchra* is the valuable new row and is the one worth adding to the heterodimer queue.

---

## What this changes elsewhere

- `p33_reciprocal.md` — the "never duplicated" sentence must be softened, and the caveat listing five
  untested species is now resolved. Both edited.
- The heterodimer queue should gain ***Delisea pulchra*** (UPI00417AE514 fusion + UPI0041795210 standalone),
  because it is the only new Regime B species from an order not already represented.
- `RESEARCH_LOG.md` line 335 is still wrong about A0A1D2AC22 and still needs reverting to
  "transcriptome-only, weak" — unrelated to this, still outstanding.

## Files

- `results/p36_reciprocal_extension.md` — this file
- `results/p36_table.tsv` — the five-species table
- `results/p36_sites_standalone.txt`, `results/p36_sites_fusion.txt` — full 13-site reads
- `data/p36/candidates.fasta`, `data/p36/fusions.fasta` — the sequences used
- `data/p36/sw.py`, `data/p36/aln_sites.py` — the two scripts, controls included
