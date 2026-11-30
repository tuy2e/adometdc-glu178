# p38 item B — control sweep of the ODC site calls

**Control status by pipeline:**

| pipeline | what it produces | residue controls | classification controls |
|---|---|---|---|
| **SEQ17**: `p17_standalone_odc.py` (local BLOSUM62 11/1 alignment to P11926) | `results/p17_standalone_odc.tsv` | **PASSED** | n/a |
| **SEQ10**: `p10_red_algal_pattern.nearest` + `site_string` | `sequence_sites` column of `results/p10_all_fusions.tsv`; class and sites in `p10_species_enzymes.tsv` | **PASSED** | DAPDC **PASSED**; AZIN1 **FAILED** |
| **STRUCT**: `p7_fusion_validation.structural` (TM-align) + p9/p10 pLDDT and offset gate | `ODC_*` columns of `p10_all_fusions.tsv` (via `p9_odc_sites_gated.tsv` for the 23) | **NOT TESTED** | **NOT TESTED** |

**Why STRUCT is not tested.** On this machine, `import tmtools` fails with:

> `ImportError: DLL load failed while importing _bindings: An Application Control policy has blocked this file.`

That is a Windows security policy, and I did not try to get around it. For the sequence pipelines, `tmtools`
was replaced by a stub that **raises an error if called**, so no structural number could be produced silently.
The structural pipeline's controls and re-run must be done on a machine where `tmtools` loads.

**Diff against the committed tables** (rebuilt in `data/p38b/`, then compared):

| table | compared | changed |
|---|---|---|
| `p17_standalone_odc.tsv` | 117 rows, every column | **0** |
| `p10_all_fusions.tsv` `sequence_sites` (all 288 "new" rows) | 288 cells | **0** |
| `p10_all_fusions.tsv` `ODC_*` (structural) | — | **not tested** (needs `tmtools`) |

Script: `scripts/p38b_site_call_controls.py`. Raw files in `data/p38b/`:
- `run.txt`;
- `CONTROL_STATUS.txt`;
- `controls.tsv`;
- `diff.tsv`, which reads "no differences";
- `p10_all_fusions_sites_rebuilt.tsv`;
- `p17_controls/`, `p17_rerun/`: complete p17 outputs.

## Controls (run first)

The 13 sites in human-ODC order: K69 H197 S200 G237 E274 P275 G276 R277 Y331 D332 C360 D361 Y389.

| control | expected | SEQ17 residues | SEQ10 residues | SEQ10 nearest reference | nearest, leave-one-out | STRUCT |
|---|---|---|---|---|---|---|
| P11926 human ODC | 13/13 `KHSGEPGRYDCDY` | `KHSGEPGRYDCDY` 13/13 ✔ | `KHSGEPGRYDCDY` 13/13 ✔ | ODC human | n/a (sites are read from P11926) | not tested |
| P07805 *T. brucei* ODC | 13/13, same | `KHSGEPGRYDCDY` 13/13 ✔ | `KHSGEPGRYDCDY` 13/13 ✔ | ODC *Trypanosoma brucei* | n/a | not tested |
| P00861 *E. coli* DAPDC | classified DAPDC | `KHSGEPGR--CEY` 10/13 | `KHSGEPGR--CEY` 10/13 | DAPDC LysA *E. coli* | **DAPDC1 *Arabidopsis*** ✔ | not tested |
| O14977 human AZIN1 | ODC-fold, non-functional | `KHSGEPGSSECDD` 9/13 | `KHSGEPGSSECDD` 9/13 | AZIN1 human | **ODC human** ✘ | not tested |

**Pass criteria, fixed before the run:**
- P11926 and P07805 13/13 in every pipeline;
- P00861 and O14977 classified correctly by SEQ10 **with their own entry removed from the reference set**
  (with it present, the nearest reference is trivially the protein itself);
- O14977 not 13/13 in STRUCT.

**The AZIN1 failure, stated plainly.**
- With AZIN1 itself removed from the references, p10's nearest-reference classifier calls human AZIN1
  **"ODC human"**. That happens even though AZIN2 (Q96A70) is in the label set: `p6_decarboxylase_partner.py`
  line 42 is `"Q96A70": ("AZIN2 human (ODC-like)", "reviewed")`.
- So **the p10 class column cannot recognise an antizyme-inhibitor-like protein unless that same protein is in
  the reference set**. An algal AZIN-like paralogue would be labelled "ODC family".
- The **site calls do catch it**: 9/13, with R277S, Y331S, D332E and Y389D. So a status that rests on the 13
  sites flags AZIN1 as non-functional. A status that rests on the class label alone does not.
- Which committed statements use the class label alone was **not tested** in this item. That belongs to item D.

**P00861 note.** DAPDC returns 10/13 by sequence. Y331 and D332 fall in a gap (`-`), and Y389 aligns to E. The
classification is correct, but the 13-site profile alone would not separate this DAPDC from a degraded ODC.

## The known trap (dashes in `p10_odc_alignment.fasta`)

Checked in the file:
- 197 rows, all 1,045 columns wide.
- The P11926 row holds residues from column 10 to column 1,045 (348 residues).
- The P07805 (*T. brucei*) row holds residues only from column 15 to column **474** (237 residues). The queue
  says 473, which is the same point counted from 0.
- AZIN1 (O14977) stops at column 474, and AZIN2 at 473.

So the trap exists in that file. **But no committed site call is read from that file.**
- `p10_odc_alignment.fasta` is named only in `p10_red_algal_pattern.py`. It is written inside `tree()` and
  used only for the neighbour-joining tree.
- Every site-calling path reads a **pairwise** alignment to full-length P11926 instead:
  - `p10.nearest`: a local alignment of the query against P11926;
  - `p17.align`: the same;
  - `p7.structural`: TM-align against residues 1-422 of the P11926 model;
  - `p3_residue_grid.align`: pairwise TM-align, cached in `data/p3_alignments/`.
- The other multiple alignment in the repo, `p21c_alignment.fasta`, is written and read only by `p21c_tree.py`
  for its tree.

**Finding:** the pipelines that built the committed tables did **not** make this mistake. A dash in a pairwise
row means "nothing aligned to that P11926 position in this protein". That is reported as "not aligned" or
"no_residue_aligned", never as lost: see `p17_standalone_odc.py`'s `state = "not aligned"`, and the `gate()` of
p9/p10, which returns `unresolved/no_residue_aligned`.

## Not done

- The STRUCT pipeline: its controls and the re-run of the `ODC_*` columns and `p9_odc_sites_gated.tsv`. Blocked by
  the `tmtools` DLL policy; to be run where `tmtools` loads, with the same script.
  - `results/p7_partner_integrity.tsv` already holds a structural control row from p7's own run: "P07805 ODC
    T. brucei (active) … 13/13". It also has O14977 at "9/13". These are earlier outputs, not a re-run made here.
- The `p10_species_enzymes.tsv` class column was not re-run row by row. The classification failure above
  applies to it.
