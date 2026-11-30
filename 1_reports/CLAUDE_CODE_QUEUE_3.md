# Claude Code queue, round 3 — one item

Written 30 Nov 2026, after p38. New file; nothing in rounds 1 or 2 is overwritten.

## Rules

Same five as `CLAUDE_CODE_QUEUE_2.md`. The fifth one especially: **state nothing a run did not produce.**
Round 2's queue broke that rule three times and p38 caught all three. If you are about to describe what a
file, script or table contains, open it and quote it, or do not say it.

---

## Item E — the sensitivity floor of the **p28** scanner

**Why.** Round 2 item A measured the floor of the **p27** scanner and found it blind to intact ODCs: it
missed all 8 real ODCs tested, at 25.2–29.7 % identity to its query, including *G. chorda*'s own
A0A2V3IYX3. But p38a then established that the repo's "no intact ODC" claim **does not rest on p27**. It
rests on **p28**, which used `scripts/p28_loci.py` — two-hit 4-mer seeding plus Smith-Waterman with
Karlin-Altschul E-values, 7 queries including human ODC P11926. Round 2 tested the wrong scanner.

The statements that depend on this, quoted in `p38a_scanner_sensitivity.md` lines 102–106:

- `results/p33_reciprocal.md` line 75 — "p28 found five decarboxylase-fold genes in that genome and no
  intact ODC among them."
- `1_reports/RESEARCH_LOG.md` line 442 — "It is the only one of the four with no intact ODC anywhere."
- `results/p28_report.md` line 14 — "No. *G. chorda* has no fifth decarboxylase-fold gene that p10 and p17
  missed."

**This is the claim the whole complementation story leans on.** If *Gracilariopsis* does have an intact ODC
that p28 was too blunt to see, then it does not need a heterodimer to make putrescine and the headline
loses its best case.

**What to run.** The same planting design p38a used, but with `p28_loci.py` and its own queries.

- Import `scripts/p28_loci.py` unchanged and run it as p28 ran it, including the E-value threshold p28
  used. Do not re-tune anything.
- Background: NBIV01 with the native fusion contig NBIV01000020.1 removed, as in p38a.
- Plant each test protein back-translated as its own extra contig, one at a time — same method, same
  caveat that this is the best case (single exon, no contig break).
- Use the same test set as p38a so the two curves are comparable: A0A2V3IZY9 (100 %), UPI00403BC8E0,
  UPI00403B59D6, P07805, O50657, P11926, A0A2V3IYX3, A0A9C7PSP6, A0A9C7Q3X8, P93351, P08432, and P00558 as
  the negative.
- **Report identity to the query p28 actually used for each call**, not to A0A2V3IZY9, since p28 ran
  7 queries. Say which query found what.

**Controls, first, as always.**

- Positive: a planted copy of a p28 query at 100 % must be called.
- Negative: human PGK1 P00558 must not be called.
- **Second positive, and this one is the real test:** p28 already reports four known genes in this genome
  with P11926 as query, at 45.7 %, 28.5 %, 27.2 % and 28.6 % identity (`p38a` lines 119–122, from
  `p28_hits.tsv`). Re-running must reproduce those four. If it does not, the harness is wrong, not p28.

**What it decides.** Write the floor as a number.

- Floor at or below ~27 % → the negative stands, and the three statements above are supported. Say so
  plainly, with the number.
- Floor above ~30 % → the negative is uninformative for intact ODCs, exactly as p27's was. All three
  statements must then be restated as "no intact ODC **detected**", and `p33_reciprocal.md` has to carry
  that caveat, because the complementation argument is built on it.
- A band, as in p38a, if nothing real exists at the levels in between. Report the band honestly rather
  than picking a midpoint.

**Output:** `results/p39_p28_sensitivity.md` + `.tsv`, one row per planted protein, plus a one-line verdict
at the top saying which of the two outcomes above applies.

---

## Not for this queue

- **The structural site-call pipeline** (`tmtools` blocked on this machine by Windows Application Control).
  Being run elsewhere — do not attempt it here and do not report it as untested-and-unassigned.
- **FAMSA alignments** (`pyfamsa` blocked). Low value: p38c established that the FAMSA alignment only
  decides which residues pair and cannot put a codon out of frame.
- **Which committed statements rely on p10's class label alone** rather than on the 13 site calls. p38b
  found that the class column calls AZIN1 "ODC human" when AZIN1 is left out of the reference set. Worth
  doing after item E, not before.
