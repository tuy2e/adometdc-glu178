# p38 item C — are the p18 / p20 codon alignments in frame?

**Control: PASSED.**
- The CDS of A0A9C7PQ51 was deliberately shifted by one base (first base dropped).
- The pair check then reported **725 mismatching columns, starting at column 1**.
- The frame check reported first bad residue 1, with an offset of **2** restoring the frame. That is the
  expected value: dropping one base is undone by skipping two more.
- The same pair unshifted is identical. The check can fail.

**Result:**
- **71 of 71** coding sequences translate exactly to their proteins, residue by residue.
- **140 of 140** pair rows give a translated codon alignment identical to the protein alignment, column by column.
  - 41 rows come from `p18_dnds.tsv` (both CDS kept) and 99 from `p20_dnds_ci.tsv`. That is 136 unique pairs:
    4 pairs appear in both tables.
  - 0 mismatches.
  - That covers 118,460 codon pairs used for dN/dS, summed over the rows.
- **No frame shift found.**

**One limit, stated plainly.** The p18/p20 protein alignments were made with FAMSA (`pyfamsa`). On this machine
`import pyfamsa` fails:

> `ImportError: DLL load failed while importing _famsa: An Application Control policy has blocked this file.`

So were `tmtools` (item B) and anything that imports it, including p20. Both were replaced by stubs that
**raise if called**. `p18.align` was replaced by a substitute protein aligner: Biopython global, BLOSUM62,
gap 11/1, free end gaps.

- **The exact FAMSA alignments behind the published dN/dS numbers were therefore not re-created.**
- What was tested is the part that decides the frame:
  - (1) every CDS against its protein;
  - (2) the codon threading, running p20's own `pair_codons` unchanged on an alignment of every pair.
- The threading reads codons by residue number. Both scripts use the same line:
  - `scripts/p18_dnds.py` line 228: `k1, k2 = cds[x][3 * (p1 - 1):3 * p1], cds[y][3 * (p2 - 1):3 * p2]`;
  - `scripts/p20_dnds_ci.py` line 182: `k1, k2 = cx[3 * (p1 - 1):3 * p1], cy[3 * (p2 - 1):3 * p2]`.
- So, given CDS that are in frame (tested: 71/71), the codon taken for any aligned residue translates to that
  residue, **whichever protein alignment is used**. The specific FAMSA alignment affects *which* residues are
  paired, and so the dN/dS values. It cannot put a codon out of frame.
- That residue pairing is **not tested** here.

Script: `scripts/p38c_codon_frame_check.py`. Files:
- `results/p38c_codon_frame_check.tsv`: one row per pair;
- `data/p38c/p38c_cds_frame.tsv`: one row per CDS, with its ENA source;
- `data/p38c/CONTROL_STATUS.txt`;
- `data/p38c/run.txt`.

## Method

- **Pairs:** every row of `results/p18_dnds.tsv` with `cds1` and `cds2` both "kept", plus every seq1/seq2 pair
  in `results/p20_dnds_ci.tsv`, with duplicates removed within each table. That is 140 pair rows (136 unique
  pairs) over 71 proteins.
- **CDS:** fetched with `p18.cds_for`, read from the cached ENA records in `data/p18_cds/` and `data/p20_cds/`
  through p20's `cached()`. No network was needed.
- **Frame check per CDS:** translate it and compare with the protein residue by residue. On a mismatch, report
  the first bad residue and the base offset (1 or 2) that restores the frame.
- **Pair check:**
  - Align the two proteins.
  - Build the full codon alignment over every column (a gap becomes `---`), translate it, and compare it column
    by column with the protein alignment.
  - Separately, translate every codon pair that `pair_codons` returns for dN/dS and check it against its
    residues.

## A bug in my check, fixed

On the first run the control was reported **FAILED**. The shift *was* caught (725 mismatching columns), but my
offset reporter compared the re-framed sequence with the wrong residue. After a lost base, skipping two bases
realigns to the *next* residue. This was a bug in the p38c diagnostic code, not in p18 or p20. It was fixed, and
the full run repeated. The control result above is from the repeated run.

## What this means for existing claims

- p18 and p20 dN/dS: **no frame error**. The "nothing in p18 or p20 records this being checked" gap is closed for
  frame.
- Not covered: whether the FAMSA residue pairing itself is good, and the dN/dS values themselves. Neither was
  recomputed.
- No existing file was changed.

## Not done

- No re-creation of the FAMSA alignments (pyfamsa blocked). Not tested: rerunning this script where `pyfamsa`
  loads, with the `p18.align = substitute_align` line removed, would check the exact alignments.
