# p38 item A — sensitivity of the p27 genome scanner

**Controls: PASSED.**
- Positive: A0A2V3IZY9 at 100 %, called.
- Negative: human PGK1 P00558, not called.

**Sensitivity floor, as numbers:**
- **lowest identity called: 45.7 %** (*Gracilaria gracilis* fusion, UPI00403B59D6);
- **highest identity tested and missed: 29.7 %** (*T. brucei* ODC, P07805).

The floor therefore lies between 29.7 % and 45.7 %. **Nothing between 29.7 % and 45.7 % was tested**: the repo
holds no real sequence in that band (see "Identity levels").

**Every real ODC tested was missed.** Against this query, intact ODCs sit at 25.2-29.7 % identity, because the
query's own ODC half is degraded. All 8 were missed. That includes *G. chorda*'s own ODC-family gene,
A0A2V3IYX3, which is present in this genome (NBIV01000025.1). Most produced 0-4 distinct 5-mer seeds. A window
needs 15 to reach the 15 windows that p27 aligns.

**Decision under the queue's rule.** The floor is above every intact-ODC identity level. So **for intact ODCs,
the p27-scanner negative means nothing.** No claim of "no intact ODC" may rest on the p27 scanner.

**However, the repo's "no intact ODC" claim does not rest on the p27 scanner.** It rests on p28, which used a
different scanner. See "What the claim actually rests on". **p28's scanner was not tested here.**

Script: `scripts/p38a_scanner_sensitivity.py`. Table: `results/p38a_scanner_sensitivity.tsv`, one row per test
protein. Raw files in `data/p38a/`:
- `run.txt`;
- `CONTROL_STATUS.txt`;
- `background_top_windows.tsv`;
- `all_rows_including_controls.tsv`;
- `plants/`: every planted contig;
- `P00558.fasta`.

## Method

- **Scanner:** `p27_genome_scan.py`, imported unchanged and run as p27 ran it.
  - Query: A0A2V3IZY9.
  - Seeding: exact 5-mer seeds; windows ranked by distinct query 5-mers.
  - Alignment: only the top `TOP` = 15 windows are aligned, by Smith-Waterman (BLOSUM62, gap 11/1).
- **Background ("a genome where the answer is known"):** NBIV01 with the native fusion contig NBIV01000020.1
  removed. That leaves 1,210 contigs, 39,833 seeded windows.
- **Planting:**
  - Each test protein was back-translated, with one fixed codon per amino acid, and planted on its own as one
    extra contig.
  - This is the **best case**: a single exon on one contig. Introns or contig breaks would only lower
    sensitivity.
  - Codon choice cannot matter: the scanner works on the translation.
  - Windows are computed per sequence and frame, so background + plant equals the background windows plus the
    plant's own windows.
- **Calling rule (fixed before the run):**
  - The planted window must be one p27 would align: its worst-case rank must be ≤ 15, with ties against
    background windows counted against it.
  - **And** its SW score must exceed the highest SW score among the 15 background windows p27 aligns:
    **96** (NBIV01000092.1 +3, 64 columns at 48.4 %).
  - The 15th background window has 15 distinct 5-mers.
- **Identity to the query:** the `S.align` identity (identical / aligned columns), which is the number p27
  reports.

## Results

| protein | what | identity to query | aligned cols | planted distinct 5-mers | rank (best-worst) | planted SW | called? |
|---|---|---|---|---|---|---|---|
| A0A2V3IZY9 | **positive control** (the query) | 100.0 % | 730 | 723 | 1-1 | 3,851 | **yes** |
| UPI00403BC8E0 | *Agarophyton chilense* fusion | 46.9 % | 683 | 41 | 1-1 | 1,410 | **yes** |
| UPI00403B59D6 | *Gracilaria gracilis* fusion | 45.7 % | 687 | 35 | 1-1 | 1,324 | **yes** |
| P07805 | ODC, *T. brucei* | 29.7 % | 323 | 4 | 4,240-7,348 | 134 | no (never aligned) |
| O50657 | Lys/Orn decarboxylase, *Selenomonas* | 29.0 % | 293 | 0 | — | — | no (no seeds) |
| P11926 | ODC, human | 28.6 % | 287 | 0 | — | — | no (no seeds) |
| A0A2V3IYX3 | *G. chorda* ODC-family standalone | 28.0 % | 50 | 0 | — | — | no (no seeds) |
| A0A9C7PSP6 | *Galdieria partita* ODC | 27.9 % | 305 | 3 | 7,348-12,660 | 50 | no |
| A0A9C7Q3X8 | *Galdieria partita* ODC | 27.7 % | 307 | 3 | 7,348-12,660 | 53 | no |
| P93351 | ODC 1B, tobacco | 25.9 % | 293 | 4 | 4,240-7,348 | 137 | no (never aligned) |
| P08432 | ODC, yeast | 25.2 % | 326 | 3 | 7,348-12,660 | 58 | no |
| P00558 | **negative control**, PGK1 | 24.0 % | 96 | 0 | — | — | **no** (correct) |

Two things in the table:

- **Seeding is where it fails.** P07805 and P93351 would actually beat the threshold if aligned (SW 134 and
  137, against 96). But with 4 distinct seeds they rank 4,240th or lower, and p27 aligns only 15 windows.
- **Score alone would not save it.** Even with seeding fixed, intact ODCs score 50-137 against a background
  maximum of 96. The margin is small or absent.

## Identity levels: what could and could not be tested

- **The queue asked for roughly 90, 80, 70, 60, 50, 40 and 30 %, using real sequences, not mutated ones.**
- I measured identity to A0A2V3IZY9 for every real sequence available:
  - `data/references/decarboxylases.fasta`;
  - `data/p10/extra_refs.json`;
  - the 8 `data/p17_standalone/*.json`;
  - the 311 entries of the p10 UniParc fusion cache.
- **Full-length real sequences exist only at 100 %, 46.9 %, 45.7 % and ≤ 29.7 %.**
  - Some cache entries reach 40-47 % only over short or one-domain stretches (49-292 columns, e.g. *Plasmodium*
    and *Closterium* AdoMetDC regions). They were not used, because "identity" there does not describe the
    whole protein.
  - The full survey output is in the scratch log; it was not kept as a result.
- So the **50-90 % and 30-45 % levels are "not tested"**.
- The two hits at 45-47 % are fusions. They are not ODCs: they carry an AdoMetDC domain that the query also
  has, which is why they are found.

## What the claim actually rests on (quoted)

- `results/p33_reciprocal.md` line 75: "p28 found five decarboxylase-fold genes in that genome and no intact ODC
  among them."
- `1_reports/RESEARCH_LOG.md` line 442: "It is the only one of the four with no intact ODC anywhere."
- `results/p28_report.md` line 14: "**No. *G. chorda* has no fifth decarboxylase-fold gene that p10 and p17
  missed.**"

p28 did **not** use the p27 scanner. It used `scripts/p28_loci.py`: two-hit 4-mer seeding plus Smith-Waterman,
with Karlin-Altschul E-values, and 7 queries including human ODC P11926. The queue's premise ("p31 item 2 found …
no second ODC") does not match `p31_pyruvoyl_adc.md`. That report searched for pyruvoyl ADCs and says only
(line 7) that "the fusion is *G. chorda*'s **only** PF01536 (eukaryotic AdoMetDC-family)" protein. It made no
genome-scan ODC claim.

**Observation, not a measured floor.** These are the P11926 rows in `results/p28_hits.tsv`. With human ODC as
query, the p28 scanner found the genome's known decarboxylase-fold genes at the following identities:

| contig | identity | E |
|---|---|---|
| NBIV01000025.1 (A0A2V3IYX3) | 45.7 % | 6.6e-75 |
| NBIV01000196.1 (A0A2V3IKW4) | 28.5 % | 5.9e-15 |
| NBIV01000040.1 (A0A2V3IW11) | 27.2 % | 1.6e-15 |
| NBIV01000020.1 (the fusion) | 28.6 % | 1.6e-07 |

These are real genes known to be there, so the p28 scanner does detect **~27-29 %** homologs in this genome. But
that is not a planted, controlled sensitivity curve. **The p28 scanner's floor is not tested.**

## What this decides

| statement | status after p38a |
|---|---|
| "no intact ODC in the genome", if based on the p27 scanner | **not supported**: the scanner misses every real ODC tested, including the one native to this genome |
| p33 / RESEARCH_LOG "no intact ODC", based on p28 | **not tested** by this item. The p28 scanner's own sensitivity was never measured with planted controls; the observation above suggests it reaches ~27 % |
| p31 item 2's statement that its genome scan negative "does not count" | **confirmed**, now with numbers |

## Not done

- No sensitivity curve for the **p28** scanner, which is the one behind the claim. Not in the queue as written.
  - 💡 Claude's suggestion (not Marc's protocol), mentioned only: the same planting design with
    `p28_loci.py` and P11926 as query would give the floor that actually matters.
- No test with introns, contig breaks, or the 30-45 % and 50-90 % levels (no real sequences available).
