# p40 — job b (*Gracilariopsis* heterodimer): interrupted run, partial result recorded

30 Nov 2026.

## Status: **no files. This is a transcribed screenshot, not a reproducible result.**

The ColabFold run of job b — *Gracilariopsis chorda* fusion + standalone heterodimer — ran for roughly
5 hours on a free-tier T4, then the Colab runtime disconnected and was recycled. The output folder
`b_gracilariopsis_he_b9785` and everything in it were lost before anything could be downloaded.

**Nothing here can be re-derived from stored data.** It is written down only so the observation is not lost,
and it must be confirmed by a re-run before it is used in any claim, figure or email.

## What was on screen

Two log lines from the prediction cell, read off a screenshot taken 30 Nov 2026 at 17:46 local:

```
2026-11-30 22:44:03,367 alphafold2_multimer_v3_model_4_seed_002 recycle=0 pLDDT=72.8 pTM=0.661 ipTM=0.835
2026-11-30 22:49:06,766 alphafold2_multimer_v3_model_4_seed_002 recycle=1 pLDDT=75.6 pTM=0.636 ipTM=0.848 tol=4.49
```

| quantity | value | note |
|---|---|---|
| model | `alphafold2_multimer_v3_model_4_seed_002` | 3rd seed of 4, not the final ranked model |
| ipTM | **0.835** (recycle 0), **0.848** (recycle 1) | interface confidence |
| pTM | 0.661, 0.636 | whole-complex confidence |
| pLDDT | 72.8, 75.6 | mean per-residue confidence |
| recycles completed | 2 of 3 | the run never reached ranking |

## What this does and does not say

**Does:** AlphaFold is confident these two chains form a complex. For comparison, the completed homodimer
control run that passed the p13 gate scored ipTM 0.88. 0.848 is in the same range, so this is not a
borderline or failed pairing.

**Does not:** say anything about *orientation*. The hypothesis is not "these two proteins stick together",
it is "they build one ODC active site across the interface, with K69 of the standalone 8.5–8.7 Å CA–CA from
C360 of the fusion, as in human ODC 1D7K" (p13). A high ipTM is consistent with that and does not
demonstrate it. **The distance was never measured, because the structure was lost.**

Also unmeasured: the inter-chain PAE, whole-chain and restricted to the two ODC regions, against the 10 Å
gate the project uses.

## Re-run

Same input. Two changes:

- **`num_seeds` = 1**, not 4. Seed_002 alone reached ipTM 0.848, so one seed answers the question; the
  full four-seed run can follow if the answer is worth hardening.
- **`save_to_google_drive` ticked.** Results are then written to Drive as each model finishes, and a
  runtime recycle cannot take them. This is the change that would have saved this run.

Everything else unchanged: `alphafold2_multimer_v3`, 3 recycles, `num_relax` 0, templates off,
`save_all` off (the PAE is in the small `*_scores_*.json`, not only in the large pickles).

Jobs c (*Porphyra*), d (*Pyropia yezoensis*) and e (*Delisea pulchra*) are unrun and should use the same
two settings from the start. Files in `data/p33_heterodimers/`.
