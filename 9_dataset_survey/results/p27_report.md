# p27: Fig 3 labels, a Gracilariopsis ADC, a second Gracilariopsis genome

Queries run 24 Nov 2026. No identifier was sent in any request. Raw API answers and downloads are in `data/p27/`.

## Short answers

1. **Fig 3 is fixed.** Bracket labels no longer touch the tip labels, and * and † are explained on the figure.
2. **No arginine decarboxylase is annotated for *G. chorda*.** The tree places all three of its standalone PLP
   decarboxylases away from the ADC references:
   - the two "DAPDC" proteins sit in a DAPDC group with UFBoot 100;
   - A0A2V3IYX3 sits on the ODC side.

   Yet the genome has the enzymes downstream of ADC (agmatine iminohydrolase plus NCPAH candidates). The annotation
   is incomplete (BUSCO 206 / 255 complete), and a member of the same family (*Gracilaria gracilis*) has a full
   biosynthetic ADC. So the tree cannot settle whether *G. chorda* has an ADC; a tblastn query is given below.
3. **There is a second "*Gracilariopsis*" genome, but it is not a usable congener.** The *G. lemaneiformis*
   assembly GCA_003346895.1 (NFUL01) is unannotated, and NCBI flags it "contaminated".
   - A translated scan finds the fusion in it at **99.6 % protein identity to A0A2V3IZY9** (2 differences in 569
     aligned residues).
   - Four other *G. chorda* proteins are 99.8–100 % identical in it.

   At the protein level this assembly is the same species as *G. chorda*. Its divergence would fall **below**
   p18's 0.05 dS floor ("too little divergence"), not inside the 0.05–1.0 window. No other *Gracilariopsis*
   assembly exists in NCBI or ENA, so the ~80 % congener test still cannot be done from public genomes.

---

## 1. Figure 3 labels

Changes, in `scripts/p26_figures.py`, `fig3()`:
- **Brackets:** placed after the right edge of the longest red-algal tip label (measured from the rendered text),
  with extra space.
- **Bracket labels shortened:** "Bangiales + Gracilariales 100", "Galdieria 100", "all red-algal fusions 98".
- **Footnote added under the legend**, with every value read from a file, not typed:
  - "Bracket values are UFBoot."
  - "* The green-lineage clade also holds 5 non-green sequences: LDC2 *Phlegmariurus tetrastichus* (plant), ODC
    tobacco (plant), 3 *Alexandrium tamarense* fusions." The list comes from the tree.
  - "† UPI0017429AE9 is 90.4 % identical to the *Rhodosorus* fusion's ODC half and has no AdoMetDC part: a fragment
    of a fusion transcript, not a standalone ODC (p21c)." The 90.4 is read from `p21c_report.md`.

The figure is 3.8 in wide (one column is 3.5 in), so at one column it prints about 8 % smaller. Only `fig3()` was
re-run; Figs 1, 2 and 4 and `p26_numbers.tsv` are unchanged. A two-line note was added under Fig 3 in
`p26_figures.md`.

## 2. Does *Gracilariopsis chorda* have an arginine decarboxylase?

### 2a. Where its three standalone PLP decarboxylases sit in the p21c tree

Source: `results/p21c_tree.treefile` and `results/p21c_sets.tsv`; the tree labels these proteins by UniParc ID.
Distances are patristic (substitutions per site) in the ML tree. For "side", the tree was rooted on human ODC for
reading only; every clade quoted is also a split of the unrooted tree.

| protein (UniParc in tree) | length | nearest reference (patristic) | nearest tip | ADC side or DAPDC side | support |
|---|---|---|---|---|---|
| A0A2V3IYX3 (UPI000D9E831A), "ODC-family", C360R | 433 | human ODC 1.92, yeast ODC 1.93, *T. brucei* ODC 1.98 | *Galdieria partita* standalone UPI0021C4E8AD (1.45) | **neither: ODC side.** Sister to two *G. partita* standalones (UFBoot 100), then with yeast ODC (UFBoot 68); outside the ADC + DAPDC clade | 100 for the red-algal trio; 68 for the yeast-ODC grouping |
| A0A2V3IKW4 (UPI000D81CFB8), "DAPDC" | 472 | *E. coli* LysA (DAPDC) 3.08, *Arabidopsis* DAPDC1 3.25 | *G. partita* standalone UPI0021C4D74F (1.45) | **DAPDC side** | 100 for the DAPDC group (below); 47 for its exact position inside it |
| A0A2V3IW11 (UPI000D836759), "DAPDC" | 427 | *Arabidopsis* DAPDC1 0.73 | *G. partita* standalone UPI0021C4D23B (0.58) | **DAPDC side**: with *G. partita* and DAPDC1 | 100 (trio with DAPDC1); 100 for the DAPDC group |

**The ADC / DAPDC split.**
- The five references form one clade of 12 sequences (UFBoot 98). It divides into:
  - **ADC:** *E. coli* SpeA + *Arabidopsis* ADC1 + ADC2, UFBoot 100;
  - **DAPDC (9 sequences):** *E. coli* LysA, *Arabidopsis* DAPDC1, both *G. chorda* "DAPDC" proteins, two
    *G. partita*, two *Rhodosorus* and one *Percolomonas* standalone. UFBoot 100.
- **No red-algal sequence falls on the ADC side.**
- **Answer:** none of the three *G. chorda* proteins is an ADC by tree placement. The two "DAPDC" calls (p10) are
  confirmed. The ODC-family call for A0A2V3IYX3 also holds.

Caveats:
- The tree is built on the ODC-half region of an ODC-family alignment.
- ADC's extra C-terminal domains (Pfam PF17810, PF17944) are not in the alignment.
- Length agrees with the placement: biosynthetic ADCs carry those extra domains and are about 630–700 aa (the
  *G. gracilis* ADC below is 665 aa), while these three are 427–472 aa.

### 2b. The rest of the genome

Source:
- `results/p10_species_enzymes.tsv` and the p10 UniParc cache
  `data/p10/uniparc_organism_id_448386_...json`. That is every *G. chorda* UniParc sequence with a
  PLP-decarboxylase, AdoMetDC, pyruvoyl-ADC (PF01862), agmatine iminohydrolase (PF04371), arginase / agmatinase
  (PF00491) or nitrilase (PF00795) Pfam feature.
- Proteome size: `data/p10/proteome_448386.json`.

| step of the arginine route | enzyme family | *G. chorda* |
|---|---|---|
| arginine → agmatine | ADC, PLP-type (PF02784 + PF17810 + PF17944) | **none.** The only PLP decarboxylases are the 3 above plus the fusion |
| arginine → agmatine | ADC, pyruvoyl-type (PF01862) | **none** |
| agmatine → N-carbamoylputrescine | agmatine iminohydrolase (PF04371) | **A0A2V3IZE8**, 386 aa |
| N-carbamoylputrescine → putrescine | NCPAH (nitrilase family, PF00795) | 4 candidates: **A0A2V3J0L5** (491 aa, 57 % identical to *Arabidopsis* NLP1/NCPAH over 288 aa) and three weaker ones (31–32 %) |
| agmatine → putrescine (agmatinase route) | arginase / agmatinase (PF00491) | **none** |

So, yes: the annotated proteome has the two enzymes downstream of ADC (AIH and a good NCPAH candidate) and no
ADC. It also has no arginase / agmatinase, which makes ornithine for ODC.

That pattern alone does not show ADC is absent:
- **The proteome is incomplete.** UniProt reference proteome UP000247409 has 10,593 proteins and BUSCO "C 206 / F
  13 / M 36 of 255". About 14 % of near-universal eukaryotic genes are missing, so a missing ADC is well within
  what this annotation can lose.
- **A relative in the same family has one.** UniParc holds a full biosynthetic ADC for *Gracilaria gracilis*:
  UPI00403B44F3, 665 aa, PF02784 111–362, PF17810 398–469, PF17944 609–662, from the ENA annotation CAN8051347.
  *Gracilaria vermiculophylla* has a shorter one (UPI00403BCE7B, 454 aa, the same three domains).
  - A third red-algal hit, UPI00020A0E68, is the same sequence as a *Pseudoalteromonas* ADC in more than 30
    bacterial entries, so it is bacterial contamination of the *G. vermiculophylla* assembly. It is not used.
  - Source: UniParc search `taxonomy_id:2763 AND feature_id:PF17810`, saved as `data/p27/rhodo_PF17810.json`.
- **The tree cannot see a protein that was never annotated.** So the tree cannot resolve whether *G. chorda* has an
  ADC. A genome search is needed.

### 2c. tblastn to run yourself

- **Query:** `data/p27/adc_query_Gracilaria_gracilis_UPI00403B44F3.fasta` (665 aa, the *G. gracilis* biosynthetic
  ADC). It is the closest ADC available, from the same family as *G. chorda*. The fusion's AdoMetDC parts in
  these two species are 55.7 % identical (p18), so a real ortholog should hit at roughly that level or above.
- **Program:** NCBI web tblastn (blast.ncbi.nlm.nih.gov → TBLASTN).
- **Database:** "Whole-genome shotgun contigs (wgs)". In the WGS field enter **NBIV01** (the *G. chorda* genome,
  GCA_003194525.1). Run it again with **NFUL01**, the "*G. lemaneiformis*" assembly: part 3 shows it is the same
  species, so it is an independent second assembly of the same genome.
- **Settings:**
  - Expect threshold 1e-5;
  - word size 5;
  - matrix BLOSUM62;
  - gap costs existence 11, extension 1;
  - compositional adjustment: conditional;
  - low-complexity filter **off**;
  - max target sequences 100;
  - genetic code 1 (standard).
- **How to read it:**
  - The three known PLP decarboxylases and the fusion will also hit, at about 25–40 % and only over the PF02784
    region (query about 111–362).
  - **An ADC hit must also cover the C-terminal ADC-specific region (query about 398–469 and 609–662), where ODC
    and DAPDC have nothing.**
  - Hits there on a contig with no known gene, at 40 % or more, would be an unannotated ADC. They may come as
    several HSPs if the gene has introns.
  - No hit anywhere in 398–662 in either assembly would make "no PLP-type ADC" a solid statement.

💡 Claude's suggestion (not Marc's protocol), not run:
- `scripts/p27_genome_scan.py` (written for part 3) runs the same kind of 6-frame scan locally in about 20 s per
  genome, and both genomes are already downloaded in `data/p27/genomes/`. Swapping its query for the ADC file
  would give a first answer without NCBI. Its 5-mer seeding is only sensitive above about 50 % identity, so a
  negative from it would not replace the tblastn.
- Li et al. 2023 (p21a) reports AdoMetDC-derived pyruvoyl ADCs in bacteria and archaea. A PF02675 search of
  *G. chorda* would cover that route too.

## 3. Is there a second *Gracilariopsis* genome?

### 3a. All assemblies in Gracilariaceae (NCBI taxid 31469)

Sources:
- NCBI Datasets `genome/taxon/Gracilariaceae/dataset_report` (all assembly versions), in
  `data/p27/ncbi_genomes_Gracilariaceae.json`;
- ENA portal `result=assembly`, `tax_tree(31469)`, in `data/p27/ena_assembly_Gracilariaceae.tsv`;
- ENA `result=tsa_set`, in `data/p27/ena_tsa_Gracilariaceae.tsv`;
- UniParc counts per taxon (PF01536 hits saved as `data/p27/uniparc_PF01536_<taxid>.json`).

| assembly | species | level | annotated (NCBI) | AdoMetDC-PLP fusion |
|---|---|---|---|---|
| GCA_003194525.1 (NBIV01) | ***Gracilariopsis chorda*** | contig | **yes** (10,813 protein-coding) | yes: A0A2V3IZY9 (the query) |
| GCA_003346895.1 (NFUL01) | ***Gracilariopsis lemaneiformis***, cultivar 981 (Shanghai Jiao Tong Univ., 2018) | scaffold, 88.7 Mb, 13,775 scaffolds | **no**; NCBI flag "contaminated" | **yes, found by translated scan: 99.6 %** (below) |
| GCA_987118885 | *Gracilariopsis chorda* | complete genome, 182.5 kb (a plastid genome, from the size) | n/a | n/a |
| GCA_965643855 / GCA_030374805.1 | *Gracilaria gracilis* | contig | yes, ENA (PRJEB94023) | yes: UPI00403B59D6, **44.5 %** to A0A2V3IZY9 (p18) |
| GCA_965643885.1 / GCA_030374765.1 | *Agarophyton chilense* | scaffold / contig | yes, ENA (7,831) | yes: UPI00403BC8E0, **45.1 %** (p18) |
| GCA_965643895.1 / GCA_030374735.1 | *Gracilaria caudata* | scaffold | yes, ENA (10,800) | **no**: its only PF01536 protein (UPI00403B7529, 395 aa) is AdoMetDC alone |
| GCA_022539475.1 | *Gracilaria domingensis* | scaffold | yes, NCBI (11,532) | **no**: only PF01536 protein UPI0046942BCE, 466 aa, AdoMetDC alone |
| GCA_965643875, GCA_019155205.1/.2, GCA_054346105.1 | *Gracilaria vermiculophylla* | contig to chromosome | yes, ENA annotation in UniParc | **no**: only PF01536 protein UPI00403B7800, 455 aa, AdoMetDC + a zinc finger (PF00096) |
| GCA_049174655.1 | *Gracilaria salicornia* | scaffold | no | not searched (genus *Gracilaria*, expected about 45 % like *G. gracilis*) |
| GCA_042902725.1 | *Gracilaria parvispora* | scaffold | no | not searched |
| GCA_990207023 | *Gracilaria bursa-pastoris* | chromosome (ENA, listed 20 Nov 2026) | not yet | not searched |

TSA (transcriptome) sets in the family:
- *Agarophyton chilense* GEZJ01;
- *Gracilaria vermiculophylla* GILD01.

There are none for *Gracilariopsis*. UniParc holds 369 *G. lemaneiformis* sequences, none with an AdoMetDC Pfam
feature.

**Only two *Gracilariopsis* nuclear assemblies exist:** NBIV01 (*G. chorda*) and NFUL01 (*G. lemaneiformis*). All
the other annotated family members are *Gracilaria* or *Agarophyton*. Those already in p18 are 44–45 %, so
saturated. The three newly checked annotated ones carry no fusion protein, only an AdoMetDC alone.

### 3b. The *G. lemaneiformis* assembly: the fusion is there, at 99.6 %

NFUL01 is unannotated, and no BLAST, DIAMOND or HMMER is installed. So `scripts/p27_genome_scan.py` was written as
a small tblastn substitute (method in its docstring):
- 6-frame translation;
- exact 5-mer seeds to A0A2V3IZY9;
- windows ranked by distinct query 5-mers matched;
- Smith-Waterman alignment, BLOSUM62, gaps 11/1.

**Positive control:** the *G. chorda* genome NBIV01 returns A0A2V3IZY9 at 100 % over all 730 residues, on
NBIV01000020.1 (frame +3, nt 91,521–93,710, single exon).

Result for NFUL01 (`results/p27_genome_scan.tsv`, `results/p27_congener_control.tsv`):

| query (*G. chorda*) | NFUL01 scaffold | query residues aligned | identity |
|---|---|---|---|
| **A0A2V3IZY9 fusion** | NFUL01001935.1 (8,208 nt), frame −3 | **1–569 of 730** (AdoMetDC, linker and the first part of the ODC half; the scaffold ends there) | **99.6 %**: 2 differences, L399V and K547E, both in the ODC half; AdoMetDC 100 %, linker 100 % |
| A0A2V3IYX3 ODC-family | NFUL01001147.1 | 1–433 of 433 | 100.0 % |
| A0A2V3IKW4 DAPDC-like | NFUL01001461.1 | 1–472 of 472 | 99.8 % |
| A0A2V3IW11 DAPDC-like | NFUL01000037.1 | 1–427 of 427 | 100.0 % |
| A0A2V3IZE8 agmatine iminohydrolase | NFUL01000141.1 | 1–386 of 386 | 100.0 % |

**Nucleotide check** (`scripts/p27_flank_check.py`, `results/p27_flank_check.tsv`).
- Method: the share of each 250-bp window of the *G. chorda* fusion contig NBIV01000020.1 whose 25-mers occur
  exactly in NFUL01.
- Whole contig: 88.9 % of 25-mers found.
- Fusion gene: windows at nt 91,501–92,500 and 92,751–93,000 are 100 %; the last stretch (93,251–93,750) is at
  0–10 %. That matches the protein hit stopping at residue 569 where NFUL01001935.1 ends; the 3' end is missing or
  on an unjoined piece.
- Meaning: long runs of identical DNA. Two sequences about 20 % apart (the ~80 % congener you hoped for) would
  share almost no exact 25-mers.

**What this means for dN/dS.**
- Two amino-acid differences in 569 residues, and identical DNA over most of the gene, put this pair far below p18's
  dS floor of 0.05. In p18's terms it is "too little divergence"; no ratio can be computed from it.
- At the protein level "*G. lemaneiformis*" cultivar 981 is indistinguishable from *G. chorda*, so this assembly is
  not the ~80 % congener that the test needs. It is either:
  - the same species under another name;
  - or a very recently separated lineage.

  I did not check the taxonomic literature on *G. lemaneiformis* vs *G. chorda*, so I make no claim about which.
- I did not compute dN/dS, as instructed.

**Bug found and fixed during this work.** The first version of the scan reverse-complemented wrongly (`3 - base`
in a T/C/A/G coding), so minus-strand frames were garbage. The positive control passed because the *G. chorda*
fusion is on the plus strand. The NFUL01 copy is on the minus strand, so the first run reported "no fusion in NFUL01".
- The nucleotide check exposed the contradiction.
- After the fix, the 6-frame translation was checked against Biopython's on a random sequence (all 6 frames match),
  and both genomes were rescanned.
- All numbers above are from the fixed version.

### 3c. Where that leaves the dN/dS test

No public *Gracilariopsis* genome is a usable congener:
- one is the query species itself;
- the other is the same at the protein level.

The nearest annotated fusions remain *Gracilaria gracilis* and *Agarophyton chilense*, at 44–45 %, which are
saturated (p18). Three further *Gracilaria* assemblies are unannotated (*G. salicornia*, *G. parvispora*,
*G. bursa-pastoris*). As *Gracilaria* they are expected to sit near the 45 % of *G. gracilis*, but that was not
checked.

💡 Claude's suggestion (not Marc's protocol), not run: `p27_genome_scan.py` could scan those three in about a
minute to confirm.

## Files written

- `scripts/p26_figures.py` (edited: `fig3()` labels and footnote), `figures/fig3_odc_tree.png`,
  `figures/fig3_odc_tree.pdf`, `results/p26_figures.md` (two-line note under Fig 3)
- `scripts/p27_genome_scan.py`, `results/p27_genome_scan.tsv`
- `scripts/p27_congener_control.py`, `results/p27_congener_control.tsv`
- `scripts/p27_flank_check.py`, `results/p27_flank_check.tsv` (250-bp windows; the 5-kb run was overwritten)
- `data/p27/`:
  - API answers: `ncbi_tax_Gracilariaceae.json`, `ncbi_genomes_Gracilariaceae.json`,
    `ena_assembly_Gracilariaceae.tsv`, `ena_tsa_Gracilariaceae.tsv`, `uniparc_PF01536_*.json`, `rhodo_PF*.json`,
    `UPI00403B44F3.json`, `UPI00403BCE7B.json`, `UPI00020A0E68.json`, `lem_report.json`, `h_*.txt`, `hp.txt`;
  - genome FASTA: `genomes/GCA_003194525.1.fna`, `genomes/GCA_003346895.1.fna`;
  - tblastn query: `adc_query_Gracilaria_gracilis_UPI00403B44F3.fasta`.
- `results/p27_report.md`
