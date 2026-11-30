# p30 ColabFold inputs — homodimers, prepared 30 Nov 2026

Seven homodimer jobs. Each `*_COLAB.txt` holds `SEQUENCE:SEQUENCE` on one line, ready to paste or feed
to a pipeline. Nothing to edit.

Sequences come from the project's own UniParc cache
(`data/p10/uniparc__feature_id_PF01536_OR_feature_id_PF02675_AND_feature_id_PF02784_OR_feature_id_PF00278_.json`),
the same search that produced the fusion set. All seven begin with Met and contain only the 20 standard
amino acids.

## Settings (as `data/p16_colabfold/README.md`)

`alphafold2_multimer_v3`, `num_seeds` 4, `num_recycles` 3, `template_mode` none, `num_relax` 0,
`pair_mode` unpaired_paired, `save_all` on so the PAE arrays are written.

**Keep the whole output, not the top-ranked PDB.** The inter-chain PAE is what every downstream
analysis uses; a ranked structure without it cannot be scored.

## Why these settings and not the earlier ones

The seven dimer predictions in `data/p11_af_results/` were a one-seed pilot run on AlphaFold Server and
all seven failed the 10 Å inter-chain PAE gate (p13). The same question run properly — human AdoMetDC
on ColabFold, `alphafold2_multimer_v3`, four seeds — came back at **ipTM 0.88, mean inter-chain PAE
7.6 Å, 6.1 Å over residues with pLDDT ≥ 70**, comfortably inside the gate. The pilot settings were the
problem, not the biology.

## The jobs, smallest first within each tier

| # | accession | organism | monomer aa | dimer residues | why |
|---|---|---|---|---|---|
| **01** | UPI00403B59D6 | *Gracilaria gracilis* | 757 | 1514 | **Priority.** A red-algal fusion inside the degraded clade that **retains both K69 and C360** (p29). If its ODC half models as intact, the "degraded in every red-algal fusion" statement needs qualifying in the paper. Currently unscored because it has no model. |
| **02** | UPI0034ACD96C | *Heribaudiella fluviatilis* | 1176 | 2352 | **Priority.** Brown alga (Stramenopiles), sister to the red-algal group in the p21c tree. All three key positions are substituted at sequence level: K69→A, R277→Q, C360→S (p29). A confirmed degraded fused ODC half here would put the pattern in a **third** supergroup. |
| 03 | A0AAD9ING6 | *Prototheca wickerhamii* | 694 | 1388 | ODC half currently unscorable; 147-residue stretch unaligned in the existing model |
| 04 | A0A087SFF4 | *Auxenochlorella protothecoides* | 806 | 1612 | ODC half currently unscorable; 65-residue stretch unaligned |
| 05 | A0AAW1PYA1 | *Myrmecia bisecta* | 831 | 1662 | ODC half currently unscorable (site calls below the pLDDT gate) |
| 06 | A0A9P3J9N9 | *Closterium* sp. NIES-68 | 964 | 1928 | ODC half currently unscorable (site calls below the pLDDT gate) |
| 07 | A0A0G4EYD2 | *Vitrella brassicaformis* | 1029 | 2058 | ODC half currently unscorable (site calls below the pLDDT gate) |

Jobs 03–07 are the five fusions whose ODC-half calls are too uncertain to include, which is why the
green-lineage comparison currently reads 0 of 12 rather than 0 of 17.

## Two that are deliberately not here

*Auxenochlorella protothecoides* A0A1D2AC22 (partner domain only 65 aa) and *Apatococcus fuscideae*
A0AAW1STH3 (partial gene at a contig end, partner only 143 aa) are also unscorable, but their problem is
a truncated gene model, not a poor structure prediction. Refolding them would not help; they need better
gene models or to be dropped.

## What to measure when they come back

For each: inter-chain PAE (whole chain, and restricted to the ODC×ODC and AdoMetDC×AdoMetDC blocks),
ipTM, and whether the residues at the 13 human-ODC functional positions sit in place at pLDDT ≥ 70 —
the same p9 gating used for every other fusion, so the results drop straight into the existing tables.
