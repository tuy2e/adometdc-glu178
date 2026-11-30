# p33 ColabFold heterodimers: testing complementary half-sites

Two jobs, `FUSION:STANDALONE` on one line (chain A = fusion, chain B = same-species standalone ODC).
Settings as `data/p16_colabfold/README.md`: alphafold2_multimer_v3, 4 seeds, 3 recycles, no templates,
no relaxation, PAE saved.

| job | chain A (fusion) | aa | chain B (standalone ODC) | aa | total | species |
|---|---|---|---|---|---|---|
| c | A0A1X6PGY4 | 746 | A0A1X6P4I2 | 488 | **1234** | *Porphyra umbilicalis* |
| d | A0ACC3CDY0 | 1072 | A0ACC3BYM5 | 582 | **1654** | *Pyropia yezoensis* |

## Why

An ODC active site is built across the subunit interface: K69 from one chain, C360 from the other
(8.5–8.7 Å CA–CA in human ODC 1D7K, p13). In all three species below, **neither protein is a functional
ODC on its own**, but the two are broken at complementary positions:

| species | fusion | standalone |
|---|---|---|
| *Gracilariopsis chorda* (job b, p22) | K69→**R**, C360 kept | K69 kept, C360→**R** |
| *Porphyra umbilicalis* (job c) | K69→**R**, C360 kept | K69 kept, C360→**N** |
| *Pyropia yezoensis* (job d) | K69→**R**, C360 kept | K69 kept, C360→**N** |

Full analysis and caveats: `results/p33_reciprocal.md`.

Job d is the one Marc requested (his email of 23 Nov), with the accessions he named; 1,654 residues matches
his figure. Job c is the same test in a second species.

## What to measure

- inter-chain PAE, whole chain and restricted to the two ODC regions
- ipTM
- **CA–CA distance from the standalone's Lys69-equivalent to the fusion's Cys360-equivalent**, against
  8.5–8.7 Å in 1D7K — this is the whole point
- the reciprocal pair (the two lost positions), which should mark the non-functional second site
