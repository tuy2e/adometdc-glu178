# p25: manual tblastn runs, 23–24 Nov 2026 — raw results and what each showed

All run by hand on blast.ncbi.nlm.nih.gov. **NCBI deletes results after about 36 hours, so these
downloaded files are the only copy.** Request IDs are kept so the parameters can be cited in a
methods section even though the jobs themselves are long gone.

Queries are the junction queries in `data/p14_tblastn_queries/` and `data/p22_tblastn_queries/`:
the last 60 residues of the AdoMetDC Pfam match, the whole linker, and the first 60 residues of
the PLP-decarboxylase match. A hit only counts if one subject sequence aligns across the junction
in a single HSP — partial hits to one domain prove nothing, because every one of these species has
both enzymes separately.

Settings throughout: tblastn, NCBI web defaults (word size 5, expect 0.05, max 100 target
sequences), database and organism as listed.

## Summary

| RID | query | database | organism filter | result |
|---|---|---|---|---|
| G90R03A3014 | 06 *Percolomonas cosmopolitus* | TSA | *P. cosmopolitus* | **self-hit only.** HBGD01001067.1 at 100 % over all 191 aa. MMETSP0759 is the assembly the UniProt entry was built from, so this is circular. Useful by-product: 3 partial hits are standalone ODC-family transcripts reading `YAVKCNPNK` (K69 present) where the fusion reads `YTVSCN` (K69→S) |
| G90YBCU2014 | 01 *Adiantum capillus-veneris* | TSA | *A. capillus-veneris* | **positive.** GLJD01021603.1, 73.5 % over the full 219 aa. Full-length junction coverage including the linker at 73.5 % means a genuine **second, paralogous fusion gene** in this species — previously unknown. Also a dN/dS candidate pair (see p18/p20: 78 % was the usable window) |
| G92XD0DT014 | 02 *Chloropicon primus* | TSA | genus *Chloropicon* | **positive, independent species.** Two ***C. maureeniae*** transcripts span the whole 264 aa: HBQS01015189.1 (51.1 %) and HBQA01027382.1 (35.8 %). TSA holds no *C. primus* data, so the genus-level search is what made this work |
| G9398PD0014 | 03 *Gracilariopsis chorda* | TSA | *Gracilariopsis vermiculophylla* | **positive, independent species.** Six *Gracilaria vermiculophylla* contigs at 36.1 %, all 100 % query coverage. All from cluster 14487, so one gene assembled six ways, not six genes |
| G93DG87A016 | 04 *Pycnococcus provasolii* | TSA | *P. provasolii* | **inconclusive.** No full-length hit. Three contigs from the same assembly tile the query (1–33, 22–134, 128–309) at ~98 %. Fragmented assembly, not evidence either way |
| G93G0FXN014 | 05 *Ceratopteris richardii* | TSA | *C. richardii* | **positive, four independent projects.** 85 hits; full-length 100 % matches from GBGN02, GLAE01, HANB01 and GJAK01 — separate sequencing efforts, same intact junction |
| G93UWGC3014 | 07 *Tetraselmis* sp. GSL018 | TSA | *Tetraselmis* | **positive, genus-wide.** Besides 3 self-hits at 100 %, the full junction appears in ***T. astigmatica*** (53.9 %), ***T. subcordiformis*** (52.3 %), ***T. chuii*** (51.9 %), ***T. suecica*** (51.9 %) and ***T. striata*** (51.0 %). The fusion is conserved across the genus |
| G93WYMV8014 | 08 *Auxenochlorella protothecoides* | TSA | *A. protothecoides* | **partial.** One hit, GDKF01001914.1, 100 % identity over query 1–247 of 265 — spans the junction and runs into the PLP domain. Likely same-source |
| G9RCT1H2016 | *Galdieria partita* (p22 query) | **nt** | genus *Galdieria* | **not transcript evidence.** XM_005709307.1 and XM_005709306.1 (*G. sulphuraria*) cover 100 % at 78.2 %, but `XM_` = RefSeq models predicted from the genome, not observed transcripts. Shows an independently annotated sister species makes the same fused protein; nothing more. TSA has no *Galdieria* RNA at all |
| G9RH0YUR014 | *Klebsormidium nitens* (p22 query) | TSA | *K. nitens* | **positive, settled.** Three transcripts span the whole 225 aa: JO257453.1 (100 %, strain UTEX 321, PRJNA51159), GBSO01022698.1 (100 %, PRJNA242253), GFXY01006605.1 (**78.8 %**, PRJNA399177). Three separate projects, none the genome project (PRJDB718). ⚠️ All are deposited as ***K. flaccidum***, the old name — write it that way |

## The *Galdieria* SRA searches (the three that settled it)

TSA has no *Galdieria* RNA, but SRA holds 59 Illumina RNA-seq runs for *G. partita*. Run
**DRR620710** (BioProject **PRJDB19545**) was used because PRJDB19545 is separate from the genome
project PRJDB12742 — so this is independent evidence. Reads are 2×150 nt, i.e. ~50 aa each, so no
single read spans the 234 aa query; the evidence is a tiled, overlapping set.

Same query each time (`data/p22_tblastn_queries/01_Galdieria_partita_A0A9C7PQ51.txt`), database
**SRA**, accession **DRR620710**, differing only in the Query subrange box:

| RID | subrange | result |
|---|---|---|
| G9YDJGUD016 | none (whole query) | 100 reads, all crossing the AdoMetDC→linker boundary, query 17–78, nearly all 100 % identity. Capped at 100 hits, which is why the rest of the query went unexamined |
| GAG65BB6016 | 120–234 | 100 alignments over query 123–227. **69 reads span the linker→ODC boundary at query 174**; 35 reach query 227, well inside the ODC domain. Essentially all 100 % |
| GAGCVEFM016 | 70–135 | 100 reads over query 70–135, **no uncovered position in that window**, depth at the 100-hit cap across the middle. 68/100 exactly 100 %, median 100 %, minimum 94 % |

**Together: continuous read coverage of query 17–227 at ~100 % identity, with the three windows
overlapping at both seams (70–78 and 123–135).** The alignments run contiguously with no gaps,
so the corresponding nucleotides are joined in the transcript — the 53 nt intron the gene model
predicts in the linker really is spliced out. *Galdieria partita*'s fusion is a real, transcribed,
single gene.

## Where this leaves the set

Transcript evidence across the junction now exists for *Klebsormidium*, *Ceratopteris*,
*Chloropicon* (as *C. maureeniae*), *Gracilariopsis* (as *Gracilaria vermiculophylla*),
*Tetraselmis* (five extra species), *Adiantum*, *Auxenochlorella* and *Galdieria*.
*Pycnococcus* is inconclusive and *Percolomonas* can only ever be circular, because its UniProt
entry derives from the only transcriptome that exists for it.

---

## Added 24 Nov 2026 — the *Gracilariopsis* controls and the two genome searches

### *Gracilariopsis chorda* controls (p27)

| RID | query | database | organism filter | result |
|---|---|---|---|---|
| GAHC05N6014 | human ODC P11926, 461 aa | WGS | *Gracilariopsis chorda* | **no hidden intact ODC.** Only three loci in the genome match the ODC fold; two are already accounted for and the third is the degraded fusion itself. Nothing in this genome encodes an undamaged ODC, so the species really has lost the activity rather than keeping a spare copy elsewhere |
| GAKU2FA3014 | *Gracilaria gracilis* ADC UPI00403B44F3, 665 aa | WGS | *Gracilariopsis chorda* | **no PLP-type arginine decarboxylase.** One hit at 24 % covering only query 90–393. The two ADC-specific regions (PF17810 at 398–469 and PF17944 at 609–662) have **no coverage at all**, so the hit is the shared PLP-decarboxylase core, not an ADC. ⚠️ A pyruvoyl-type ADC (the kind in Li 2023) would not be found by this query and needs a separate PF02675 search |

### Genome searches for fusion gene copy number (p29)

Both used the junction queries from `data/p14_tblastn_queries/`, tblastn, database **wgs**, filtered by
**Organism** (the WGS Project field rejects the project accession — use the Organism radio button).

| RID | query | organism filter | result |
|---|---|---|---|
| GAMFFYRW016 | 01 *Adiantum capillus-veneris* (219 aa) | *A. capillus-veneris* (JABFUD02) | **fusion confirmed, second copy NOT found.** Chromosome 10 (JABFUD020000010.1), 56,240,364–56,241,020, **100 % over all 219 aa**, 657 nt = 219 codons exactly, no gaps → one continuous exon, a real genomic gene. But the next best hit is only **47 % over 72 aa**, and every other hit is confined to query ~139–215 (the PLP-decarboxylase tail) — these are the species' ordinary standalone decarboxylases. **Nothing at ~73 % across the full junction.** The TSA contig GLJD01021603.1 (73.5 % full length, RID G90YBCU2014) has no home in this genome |
| GAMH8U9D014 | 04 *Pycnococcus provasolii* (309 aa) | *P. provasolii* | **settled, positive.** Two hits, both **100 % over all 309 aa**, 927 nt = 309 codons exactly, no gaps: CAKZSG010000024.1 (contig atg000024l) 117,010–117,936, and BNJQ01000011.1 (Scaffold_11) 240,505–241,431. These are **two independent genome assemblies** of the species and they agree exactly. One locus, one continuous exon. The three TSA contigs that tiled the junction (RID G93DG87A016) were fragments of one transcript from this one gene, not evidence of separate genes. *Pycnococcus* moves from **inconclusive → confirmed** |

### What the *Adiantum* negative means

The second fusion copy claimed from TSA on 23 Nov is **not supported**. A paralogue at 73.5 % amino-acid
identity would be roughly 80–85 % identical in DNA and tblastn would have found it easily across the full
219 aa; it is absent. Note also that the TSA search returned the 73.5 % contig but **no 100 % self-hit** —
the transcriptome contains a diverged relative but not the gene the genome actually carries. That pattern
points at the TSA contig coming from somewhere other than this genome (a contaminating organism in the RNA
sample, or a chimeric assembly) rather than at a real paralogue.

**Not yet run, and the test that would settle it:** blastn the contig GLJD01021603.1 itself against (a) the
*Adiantum* WGS genome and (b) nt with no organism filter. A real second copy gives a ~100 % genomic locus in
(a); a contaminant gives a high-identity hit to some other organism in (b).

Until that is done, **do not write that *Adiantum* has two fusion genes.** The confirmed statement is the
narrower and still useful one: *Adiantum*'s fusion is a genuine single-exon gene sitting on chromosome 10.
