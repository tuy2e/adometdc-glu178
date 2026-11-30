# p38 item D — sweep of the reports for claims no file supports

**Control: PASSED.** Before the sweep, the extractor was given four planted claims with known answers:
- the two p31 errors (the p27 docstring "50 %" line, and a `p10_all_fusions.tsv` span column);
- "q3 never run";
- one true docstring quote.

It judged all four correctly (`data/p38d/CONTROL_STATUS.txt`).

**Scope, stated exactly.**
- **Files swept:** `1_reports/*.md` (14 files) and `9_dataset_survey/results/*.md` (45 files).
- **Claims checked:** a claim was checked only if it names a file in backticks. These forms were checked:
  - (A) the file exists;
  - (B) text quoted on the same line is in that file;
  - (C) a backticked column is or is not in that table's header;
  - (D) "not run / never run" is said of a script while its own outputs exist.
- **Not swept:** statements about file contents that do not name the file in backticks, or that make a
  non-mechanical claim (e.g. "table X shows 16 of 23 …"). These are **unverifiable by this sweep**. This is a
  partial sweep, not a proof that the rest is correct.

Script: `scripts/p38d_claim_sweep.py`. Every extracted claim with its automatic verdict is in
`data/p38d/claims.tsv` (588 rows). The automatically flagged rows are in `data/p38d/flagged.txt`. Every flagged
row was then checked by hand. The verdicts below are the hand-checked ones.

**A bug of mine, fixed before these results:** the first pass excluded the whole `data/p27/` and
`data/p31_gracilaria/` folders from its file index (meant only for the genome files). That falsely flagged 18
existing files as missing. The size limit alone now excludes the genomes, and the run was repeated.

---

## 1. CONTRADICTED (quoted exactly)

| # | where | text | what the file shows |
|---|---|---|---|
| 1 | `9_dataset_survey/results/trackB_fusion_validation.md` line 101 | "**Still to add from `scripts/q3_fusion_gene_models.py` (not yet run):**" | q3 ran on 19 Nov. Its outputs exist: `results_81/q3_junction_introns.tsv`, `q3_genome_intron_samples.tsv`, `q3_assemblies.tsv`, `q3_proteome_scan.tsv`, `q3_summary.txt` (already flagged in p31; still uncorrected in that file) |
| 2 | `1_reports/CLAUDE_CODE_QUEUE.md` line 104 | "`scripts/q3_fusion_gene_models.py` was written on 17 Nov and **never run**." | the same outputs exist (already flagged in p31) |
| 3 | `1_reports/CLAUDE_CODE_QUEUE.md` line 43 | "Pfam spans are in `results/p10_all_fusions.tsv`." | that file's header has no span columns. `results/p7_linkers.tsv` has `adometdc_end` and `plp_start` (already flagged in p31) |
| 4 | `1_reports/CLAUDE_CODE_QUEUE_2.md` line 51 | "The pipelines that generated `p17_standalone_odc.tsv` and the `ODC_*` columns of `p10_all_fusions.tsv` have never been run against a protein whose answer is known." | **Half wrong.** The structural pipeline behind the `ODC_*` columns *was* run on known proteins. `scripts/p7_fusion_validation.py` line 50 is `CONTROLS = {"P07805": "ODC T. brucei (active)", "O14977": "AZIN1 human (inactive)", "Q96A70": "AZIN2 human"}`, and `results/p7_partner_integrity.tsv` records "P07805 ODC T. brucei (active) … 13/13" and O14977 at "9/13". True for p17 (no controls in that script). |
| 5 | `1_reports/CLAUDE_CODE_QUEUE_2.md` line 78 | "Nothing in p18 or p20 records this being checked." | **Partly wrong.** The `p18_dnds.py` docstring (line 13) records a per-CDS frame check: "A CDS is kept only if its translation (standard code, /codon_start honoured, final stop removed) equals the UniParc protein exactly". Line 142 implements it. True that the *codon alignment* itself was not checked against the protein alignment (now done in p38c: 140/140 identical). |
| 6 | `1_reports/CLAUDE_CODE_QUEUE_2.md` line 21 | "p31 item 2 found no pyruvoyl ADC and no second ODC in the *Gracilariopsis chorda* genome" | `results/p31_pyruvoyl_adc.md` searched for pyruvoyl ADCs only and makes no "no second ODC" claim. Its line 7 is about PF01536: "the fusion is *G. chorda*'s **only** PF01536 (eukaryotic AdoMetDC-family)" protein. It also says its genome negative "does not count". |

Items 1-3 were reported in p31. Items 4-6 are new, and they are all in the round-2 queue itself.

## 2. Stale but superseded (not live contradictions)

| where | text | status |
|---|---|---|
| `1_reports/RESEARCH_LOG.md` line 310 | "…is in `scripts/q3_fusion_gene_models.py` and has not been run yet." (in the 19 Nov intron-size entry) | Out of date. q3's outputs are timestamped 19 Nov 14:54-15:09, and the same log records q3 results at line 334. |
| `9_dataset_survey/results/literature_adometdc_odc_fusion.md` line 204 | "**Correction to `trackB_fusion_validation.md`:** that file says "no *G. partita* genome paper found"." | `trackB_fusion_validation.md` line 152 now reads "Hirooka 2022 PNAS *G. partita* genome … earlier version of this table wrongly said none". The correction was applied, so this note describes the past. |
| `1_reports/RESEARCH_LOG.md` line 335 | the A0A1D2AC22 line | Already corrected by you ("⛔ **Corrected 30 Nov 2026.** … **That is withdrawn.**"). The sweep flagged it only because it quotes the withdrawn text. |

## 3. Supported (hand-checked)

- **(A) File references:** 504 backticked file names were found in the repo.
- The extractor could not find 20 references in the repo. By hand:
  - 13 exist **outside** the repo (below);
  - 3 resolve inside it: `results/p38d_claim_sweep.md` is this file, `p27_report.md`'s
    `uniparc_organism_id_448386_...json` is an abbreviation of an existing file, and p31_fj223132's
    `hmmscan_*.fasta/.tsv` is a pattern matching existing files;
  - 4 are unverifiable (section 4).

  The 13 outside the repo:
  - **Marc's run folder** (`…\aim1_workflow\runs\stuy__adometdc\`) holds `foldtrace_calls.tsv`, `foldseek_hits.m8`,
    `sites_used.tsv`, `prespecification.json`, `aim1_settings_used.json`, `REPORT.md`, `1MSV_A.pdb`, and
    `models/` with 1,000 files. That supports `1_reports/HANDOFF_81_double_domain.md` lines 39-41.
    This was a read-only directory listing.
  - **Other paths:**
    - `aim1_workflow/sites/adometdc.tsv` (p9_self_processing.md line 3) exists.
    - `aim1_workflow/aim1_settings.json` (RESEARCH_LOG line 14) exists.
    - `survey_README.md` (SUMMARY_for_Marc_2026-11-19.md line 190) is inside
      `Claude outputs/AdoMetDC_survey_for_Marc_2026-11-19.zip`.
    - `Marc_factcheck_CHANGELOG.md` (RESEARCH_LOG line 472) is in `Downloads\unlabeled_fp_search\Claude outputs\`.
- **(B) Quotes found in the named file:**
  - PAPERS_TO_REQUEST.md lines 20, 43, 108;
  - RESEARCH_LOG.md lines 144, 245;
  - UNVERIFIED_CLAIMS.md line 117;
  - p31_adiantum_contig.md line 79;
  - p31_fj223132.md line 57;
  - p31_summary.md line 34;
  - p38a line 104;
  - p38b line 31.
- **(B) Paraphrased quotes, checked by hand and correct in substance:**
  - UNVERIFIED_CLAIMS.md line 104 and p31_q3_notes.md lines 24 and 100, which shorten trackB line 101 with
    "…".
  - p31_gracilaria_genomes.md line 56, which quotes `p27_report.md` as "expected to sit near 45 %". The file
    reads "expected to sit near **the** 45 % of *G. gracilis*" (line 237). This is a loose quote in my own p31
    report; the substance is correct.
- **(C) Columns:**
  - RESEARCH_LOG.md line 438: "standalone decarboxylase" column of `p7_same_species.tsv`. The header has
    `n_standalone_decarboxylase`, so correct in substance.
  - p38b line 8: `sequence_sites` is in `p10_all_fusions.tsv`.
- **Queue-2 item B's alignment facts** (checked in p38b):
  - The human row covers 348 residues, which matches "P11926 residues 40-387".
  - "*T. brucei* row stops at column 473": the last residue is at column 474 counted from 1, or 473 counted
    from 0, so this is supported.

## 4. Unverifiable

| where | reference | why |
|---|---|---|
| `1_reports/RESEARCH_LOG.md` line 40 | `7_run_prep` files `2_PREDICTION_worksheet.md`, `5_LAB_LOG.md`, `4_note_to_Marc.md` | no `7_run_prep` folder found (searched the repo to depth 3) |
| `1_reports/WOW_findings_publication_assessment.md` line 2 | `WOW_findings.md` | not in the repo, and not found under `C:\Users\Soniya` to depth 4 |
| 25 wildcard references (e.g. `results/p7_*.tsv`, `data/p28/hmmscan_L*.tsv`) | patterns | not single files. The ones in p27, p28, p31 and p38 match existing files when expanded, but this was not checked one by one |
| everything outside the four claim forms above | — | not swept (see Scope) |

**Extractor false flags, dismissed by hand** (not claims about file contents):
- RESEARCH_LOG line 246 (an artifact name in quotes);
- line 369 ("7 gutted ODC halves", a historical phrase);
- line 388 (your quoted decision);
- p27_report.md line 240 ("not run" refers to a suggestion, not the script);
- p38b line 8 (`site_string` is a function, not a column);
- the "no_residue_aligned" quote at p38b line 87, which comes from p9/p10's `gate()`, as the line says, not from p17.

## Not done

- No sweep of statements that do not name a file in backticks.
- No check of numeric claims (counts, percentages) against tables.
- No check of claims in the `data/**/README.md` files. Only `1_reports/` and `results/` were in scope.
