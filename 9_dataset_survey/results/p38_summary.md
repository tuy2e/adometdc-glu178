# p38 summary — round-2 queue (`1_reports/CLAUDE_CODE_QUEUE_2.md`), items A-D

Run 30 Nov 2026, in the order A, B, C, D.
- No existing result file was modified.
- No git commit.
- No email or identifier was sent in any request.
- RESEARCH_LOG.md was not touched.

## Controls

| item | control | status |
|---|---|---|
| A scanner sensitivity | positive (query planted, 100 %) and negative (PGK1) | **PASSED** |
| B site calls | sequence pipelines, p17 and p10 (residue controls P11926, P07805) | **PASSED** |
| | p10 classification, DAPDC (P00861, leave-one-out) | **PASSED** |
| | p10 classification, AZIN1 (O14977, leave-one-out) | **FAILED**: called "ODC human" |
| | structural pipeline (TM-align) | **NOT TESTED**: `tmtools` DLL blocked by a Windows Application Control policy |
| C codon frames | deliberate 1-base shift must be caught | **PASSED**, after I fixed a bug in my own offset reporter |
| D claim sweep | 4 planted claims with known answers | **PASSED**, after I fixed a bug in my own file index |

## Contradictions with what is currently written in the repo

1. **"No intact ODC" may not rest on the p27 scanner** (item A).
   - The p27 scanner's floor lies between **29.7 % and 45.7 %** identity to its query. Nothing in that band could
     be tested.
   - It missed every real ODC tested (25.2-29.7 % to the query), including *G. chorda*'s own A0A2V3IYX3.
   - The claim in `results/p33_reciprocal.md` line 75 and `1_reports/RESEARCH_LOG.md` line 442 actually rests on
     **p28**, a different scanner, whose sensitivity was **not tested**.
2. **`results/trackB_fusion_validation.md` line 101**, "not yet run", is still uncorrected. q3 ran on 19 Nov (item D).
3. **`CLAUDE_CODE_QUEUE_2.md` line 51**: "never been run against a protein whose answer is known". The structural
   pipeline *was*:
   - `p7_fusion_validation.py` line 50 has `CONTROLS` with P07805, O14977 and Q96A70;
   - `p7_partner_integrity.tsv` records P07805 at 13/13 (items B and D).
4. **`CLAUDE_CODE_QUEUE_2.md` line 78**: "Nothing in p18 or p20 records this being checked". The `p18_dnds.py`
   docstring line 13 records a per-CDS translation check (item D). The codon alignments themselves are now checked:
   140/140 identical (item C).
5. **`CLAUDE_CODE_QUEUE_2.md` line 21** credits p31 item 2 with finding "no second ODC". `p31_pyruvoyl_adc.md`
   makes no such claim (item D).
6. **p10's class column cannot recognise an antizyme-inhibitor-like protein** unless that protein is itself in the
   reference set. AZIN1, left out, is called "ODC human". Its 13 site calls (9/13) do flag it (item B). Which
   statements rely on the class label alone was not tested.

## No contradiction found

- **p17 and p10 sequence site calls:** re-run and diffed against the committed tables. 0 of 117 p17 rows and 0
  of 288 p10 `sequence_sites` cells changed (item B).
- **The alignment-dash trap:** real in `p10_odc_alignment.fasta` (the *T. brucei* row ends at column 474 of
  1,045). But no committed site call is read from that file. All site calls use pairwise alignments to full-length
  P11926 (item B).
- **p18/p20 codon alignments:** 71/71 CDS in frame, and 140/140 pair rows identical to the protein alignment
  (item C).
  - The exact FAMSA alignments were **not** re-created, because `pyfamsa` is blocked.
  - The FAMSA alignment only decides which residues are paired. It cannot put a codon out of frame.

## Not tested this round

- The structural site-call pipeline. `tmtools` is blocked on this machine. Run `scripts/p38b_site_call_controls.py`
  where it loads.
- The p28 scanner's sensitivity: the one the "no intact ODC" claim actually rests on.
- The exact FAMSA alignments (`pyfamsa` blocked).
- Report statements that do not name a file in backticks, and all numeric claims (item D scope).

## Files

All under `9_dataset_survey/`.
- **Reports:** `results/p38a_scanner_sensitivity.md` + `.tsv`, `results/p38b_site_call_controls.md`,
  `results/p38c_codon_frame_check.md` + `.tsv`, `results/p38d_claim_sweep.md`, and this file.
- **Scripts:** `scripts/p38a_scanner_sensitivity.py`, `p38b_site_call_controls.py`, `p38c_codon_frame_check.py`,
  `p38d_claim_sweep.py`.
- **Raw data:** `data/p38a/`, `data/p38b/` (incl. `diff.tsv`), `data/p38c/`, `data/p38d/` (incl. `claims.tsv`).
