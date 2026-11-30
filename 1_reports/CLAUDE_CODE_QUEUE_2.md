# Claude Code queue, round 2 — the audit of the audit

Written 30 Nov 2026, after p36. New file, so nothing in `CLAUDE_CODE_QUEUE.md` is overwritten.

> **STATUS: items A–D are DONE.** Results in `results/p38_summary.md` and `results/p38a`–`p38d`.
>
> **Three statements in this file were wrong**, each asserted from memory without opening the file. p38
> caught all three. They are struck through and corrected in place below. The follow-up test that item A
> showed is actually needed is in `CLAUDE_CODE_QUEUE_3.md`.

## Rules (unchanged, plus one)

1. **Every item runs a positive control first.** If the control fails, stop that item and report the
   failure. Do not report the main result from a run whose control failed.
2. Do not modify an existing result file. Write new files.
3. Do not git commit.
4. No email or personal identifier in any NCBI request.
5. **NEW: state nothing that a run did not produce.** No claim from memory about what a file says — open
   the file and quote it, or do not say it. If something could not be tested, write "not tested", not a
   guess. Two errors in p31 came from this (the p27 docstring claim and the p10 span-column claim, both
   wrong, both asserted without opening the file).

---

## Item A — does the p27 genome scanner actually work at low identity? **(highest value)**

**Why this one first.** ~~p31 item 2 found no pyruvoyl ADC and no second ODC in the *Gracilariopsis chorda*
genome~~ — **wrong, corrected 30 Nov.** `p31_pyruvoyl_adc.md` searched for pyruvoyl ADCs only. It says the
fusion is *G. chorda*'s only PF01536 protein (line 7) and makes **no genome-scan ODC claim** at all. The
"no intact ODC" statement comes from **p28**, which uses a different scanner (`p28_loci.py`), so this item
tested the wrong one — see item A's result and `CLAUDE_CODE_QUEUE_3.md`. p28 found five decarboxylase-fold
genes with no intact ODC among them. That negative is what
makes the species interesting: no working ODC unless the two broken proteins pair. But the scanner's only
control passed at **100 % identity**, which shows it can find a sequence identical to the query. It does
not show it can find one at 40 %. **Until the sensitivity is measured, "no intact ODC in the genome" is
not a supported statement**, and it is load-bearing for the whole complementation story.

**What to run.** Build a sensitivity curve. Take a set of real ODC proteins spanning a range of identity to
the query used in p27 — roughly 90, 80, 70, 60, 50, 40, 30 % — and plant each, in turn, into a genome where
the answer is known. Run the scanner exactly as p27 ran it. Record the lowest identity at which it still
calls a hit.

- Use real ODCs from the references and from `p17_standalone_odc.tsv`, not mutated sequences, so the
  substitutions are realistic.
- **Positive control:** the 100 % case must be found (this reproduces p27's existing control).
- **Negative control:** a non-decarboxylase protein of similar length must NOT be called.

**What it decides.** If the floor is above ~45 %, the *Gracilariopsis* genome negative means nothing and
the claim must be withdrawn or restated as annotation-level only. If the floor is below ~35 %, the negative
stands and the claim is safe. Write the floor as a number.

**Output:** `results/p38a_scanner_sensitivity.md` + `.tsv` with one row per identity level.

---

## Item B — control sweep of every site call in the project

**Why.** Every claim in Track B rests on reading 13 specific residues out of an alignment. Two separate
coordinate bugs appeared on 30 Nov (p36), both of which produced confident, completely wrong residues. The
pipelines that generated `p17_standalone_odc.tsv` and the `ODC_*` columns of `p10_all_fusions.tsv` have
~~never been run against a protein whose answer is known~~ — **wrong, corrected 30 Nov.** The structural
pipeline *has*: `scripts/p7_fusion_validation.py` line 50 defines a `CONTROLS` block with P07805, O14977
and Q96A70, and `results/p7_partner_integrity.tsv` records P07805 at 13/13. The item is still worth
running, because those controls were never re-run against the **committed** tables as a diff, but the
premise as written was false.

**What to run.** Push these four through each site-calling pipeline, unchanged:

| sequence | what it must return |
|---|---|
| P11926 human ODC | 13/13 — K H S G E P G R Y D C D Y |
| P07805 *T. brucei* ODC | 13/13, same residues (functional ODC) |
| P00861 *E. coli* DAPDC | classified DAPDC, not ODC |
| O14977 human AZIN1 | ODC-fold, known non-functional |

Then re-run the full tables and **diff against the committed versions**. Report any row that changed.

**Known trap to check for explicitly:** in `p10_odc_alignment.fasta` the rows are domain slices of
different lengths and the human row covers only P11926 residues 40–387. A dash can mean "this row's slice
never reached here", not "residue lost" — the *T. brucei* row stops at column 473 of 1045 and so reads as a
gap at C360, a protein that certainly has the catalytic cysteine. Confirm whether the pipeline that built
the committed tables made this mistake. If it did, every "lost" call in a truncated row is suspect.

**Output:** `results/p38b_site_call_controls.md`, plus a diff table of any changed rows.

---

## Item C — are the codon alignments in frame? (p18, p20)

**Why.** dN/dS compares DNA three bases at a time. If the codon alignment is shifted by one or two bases
anywhere, or does not correspond to the protein alignment it was built from, the numbers still come out —
they are just meaningless. ~~Nothing in p18 or p20 records this being checked.~~ — **wrong, corrected
30 Nov.** The `p18_dnds.py` docstring, line 13, records a per-CDS translation check. What was genuinely
missing was a check of the codon **alignments** against the protein alignments; item C did that, and the
answer is 71/71 CDS in frame and 140/140 pair rows identical.

**What to run.** For every codon alignment behind `p18_dnds.tsv` and `p20_dnds_ci.tsv`: translate it and
compare, column by column, to the protein alignment it came from. They must be identical.

- Report the count that match and the count that do not.
- For any mismatch, report the sequence, the first bad column, and the offset.
- **Positive control:** translate one alignment, shift it deliberately by one base, and confirm the check
  catches it. A check that never fails is not a check.

**Output:** `results/p38c_codon_frame_check.md`.

---

## Item D — sweep the reports for claims no file supports

**Why.** Three of this kind have surfaced so far: a docstring line that does not exist, a script reported as
never run that had run on 19 Nov, and the Pfam span columns pointed at the wrong file.

**What to run.** Go through `1_reports/*.md` and `9_dataset_survey/results/*.md`. For every statement that
describes what a file, script or table contains, open that file and check. Produce three lists: supported,
**contradicted**, and unverifiable. Quote the exact text for anything contradicted.

**Output:** `results/p38d_claim_sweep.md`.

---

## Not in this queue, being handled elsewhere

- **Junction RNA for the 7 intron-in-linker fusions** (old item 1, failed on the URL API). Tui runs the 8
  queries from `data/p31_blast/p31_junction_queries.fasta` on the NCBI web form, control first.
- **The 1D7K dimer distance** (p13's 8.5–8.7 Å). Tui runs `p37_check_1d7k.py`.
- **The AlphaFold heterodimers** (jobs b, c, d, e). Tui runs on Colab.
- **`RESEARCH_LOG.md` line 335** — being corrected directly.
