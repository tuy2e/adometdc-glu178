# p28: every decarboxylase locus in the *Gracilariopsis chorda* genome (NBIV01)

Scripts:
- `scripts/p28_loci.py`: scan, loci and characterisation; method in its docstring.
- `scripts/p28_annotate.py`: composition evidence and verdicts; no new search.

Both reuse the six-frame translation of `scripts/p27_genome_scan.py`, with the minus-strand bug fixed in p27.

Genome: GCA_003194525.1, `data/p27/genomes/GCA_003194525.1.fna`: 1,211 contigs, 184,355,232 translated residues
in 6 frames.

## Answer

**No. *G. chorda* has no fifth decarboxylase-fold gene that p10 and p17 missed.** Every significant hit from the
seven queries falls in one of 9 loci:

| what | count | loci |
|---|---|---|
| annotated genes, each matched by its own protein at 100 % over its full length | 5 | the fusion, the ODC-family standalone, the two DAPDC-like genes, the agmatine iminohydrolase |
| low-complexity artifacts | 4 | L2, L6, L7, L9 |

The four artifacts have these features:
- Each is hit by one query only: the fusion, and only its Gly-rich degraded ODC half.
- The genomic side is a Gly/Ala/Val/Arg-rich translation of GC-rich DNA. Two of the four contain stop codons.
- None has a Pfam domain.

The two loci you asked about are known genes:

| locus you asked about | what it is |
|---|---|
| NBIV01000020.1 @93,405 | the C-terminal end of the fusion's own ODC half |
| NBIV01000040.1 @46,888 | the DAPDC-like gene A0A2V3IW11; the ADC query hit only the PLP-domain core it shares with DAPDC |

**The *G. gracilis* ADC query finds no ADC in the genome.** Its only significant hit (E 2.9e-07) is the DAPDC-like
A0A2V3IW11, over the shared PLP-decarboxylase core (query 90–393, 28 %). Nothing in the assembly matches the
ADC-specific C-terminal regions (query 398–469 and 609–662) even at E ≤ 0.01. This agrees with your manual BLAST.

Caveat: the scan is less sensitive than tblastn (see Method), and the assembly is contig-level.

## Coordinate note (important for reconciling)

The p27 report gave the fusion as "NBIV01000020.1 30507–31236". Those are **amino-acid positions in frame +3**,
not nucleotides; the p27 TSV labels them `frame_aa_from` / `frame_aa_to`. In nucleotides the fusion gene is
**NBIV01000020.1:91,521–93,710**.

Your human-ODC BLAST hit at 93,405–93,704 therefore lies inside the fusion gene, ending 6 nt before the end of its last codon. It is
the C-terminal end of the fusion's ODC half, not a separate locus. All coordinates below are forward-strand
nucleotides (1-based).

## The locus table

From `results/p28_loci.tsv`. Significant means E ≤ 1e-5. GAVR % is the share of Gly + Ala + Val + Arg in the
translated genomic segment; the five real genes have 28–39 %.

| locus | contig : nt | strand | assigned to | confidence | queries hitting (identity, query range, E) | your BLAST | GAVR % / stops |
|---|---|---|---|---|---|---|---|
| L1 | NBIV01000020.1 : 91,521–93,710 | + | **A0A2V3IZY9**, AdoMetDC-ODC fusion | certain: 100 % over 1–730 of 730 | fusion 100 % 1–730 (E 0); human ODC 28.6 % 66–411 (E 1.6e-07) | GAHC05N6014 @93,405–93,704, 31.4 %: **inside this gene** | 38.8 / 0 |
| L3 | NBIV01000024.1 : 64,331–65,488 | + | **A0A2V3IZE8**, agmatine iminohydrolase | certain: 100 % over 1–386 of 386 | AIH only | – | 36.5 / 0 |
| L4 | NBIV01000025.1 : 53,567–54,865 | + | **A0A2V3IYX3**, ODC-family standalone (C360R) | certain: 100 % over 1–433 of 433 | itself 100 %; human ODC 45.7 % 8–407 (E 6.6e-75); IKW4 30.4 %; IW11 28.2 % | GAHC05N6014 @53,765–54,847, 41.7 % | 30.5 / 0 |
| L5 | NBIV01000040.1 : 46,669–48,027 | + | **A0A2V3IW11**, DAPDC-like | certain: 100 % over 1–427 of 427 | itself 100 %; IKW4 28.8 % (E 9.6e-29); human ODC 27.2 % (E 1.6e-15); IYX3 28.2 %; *G. gracilis* ADC 28.1 % q90–393 (E 2.9e-07) | GAKU2FA3014 @46,888–47,757, 24.1 %, q90–393 | 27.9 / 0 |
| L8 | NBIV01000196.1 : 11,054–12,469 | + | **A0A2V3IKW4**, DAPDC-like | certain: 100 % over 1–472 of 472 | itself 100 %; IW11 29.8 % (E 3.3e-28); IYX3 30.4 %; human ODC 28.5 % (E 5.9e-15) | GAHC05N6014 @11,315–12,349, 27.0 % | 34.5 / 0 |
| L2 | NBIV01000021.1 : 25,627–26,361 | + | none: **low-complexity artifact** | fusion only, 44.1 % over q436–667, E 4.6e-06 | fusion only | – | 49.8 / **3** |
| L6 | NBIV01000066.1 : 159,567–160,079 | − | none: **low-complexity artifact** | fusion only, 45.4 % over q503–719, E 7.9e-06 | fusion only | – | **67.8** / 0 |
| L7 | NBIV01000089.1 : 144,545–145,375 | + | none: **low-complexity artifact** | fusion only, 34.5 % over q434–723, E 5.5e-07 | fusion only | – | **65.7** / 0 |
| L9 | NBIV01000250.1 : 44,050–44,700 | − | none: **low-complexity artifact** | fusion only, 40.9 % over q477–662, E 2.7e-06 | fusion only | – | **57.6** / **1** |

All four of your manual BLAST hits fall in named loci. None is unexplained.

**Weak hits** (1e-5 < E ≤ 0.01; all 75 listed in `results/p28_hits.tsv`, each with an `assignment` column):
- **72** are low-complexity: GAVR ≥ 50 % or a stop codon inside.
- **3** sit just under the cut-off (GAVR 47.5–48.3 %): NBIV01000043.1 166,085–166,690, NBIV01000360.1
  66,520–67,215 and NBIV01000680.1 7,383–8,078. All three are hit by the fusion query only, again only in its ODC
  half (query 452–690), at E 6e-4 to 1e-3.
  - Checked by hand: no Pfam domain (EBI hmmscan); best decarboxylase-reference score 49–57 (trivial); neither
    K69 nor C360 aligns to human ODC.
  - Not decarboxylases.
  - The last two carry an identical 273-aa segment, a duplicated stretch in the assembly.
  - Output: `data/p28/weak_check.txt`.

## Why the four unassigned loci are artifacts, not a fifth gene

1. **Only the fusion query finds them, and only in the same region**, residues 434–723, its degraded ODC half.
   - In that region the fusion itself is 55.9 % G+A+V+R, against 26.8 % in residues 1–433.
   - It ends in runs like "…GAVAVVGGGGGGGGRGGG".
   - Human ODC, the ADC and both DAPDC-like queries align to every real decarboxylase gene here (L4, L5, L8) but
     to none of these four. A real decarboxylase-fold gene would be found by human ODC first.
2. **The genomic side is low-complexity.** It is 50–68 % G+A+V+R, against 28–39 % in the five real genes. GC-rich
   DNA read in any frame gives this composition, because GGN, GCN, GTN and CGN code G, A, V and R.
   - L2 and L9 have in-frame stop codons inside the aligned stretch (3 and 1), so they are not even exons.
   - The four segments also resemble one another at 30–49 % identity: the same composition, not a gene family.
3. **No Pfam domain in any of them.** EBI hmmscan against Pfam 37.2 found nothing significant in the stop-to-stop
   reading frame around each (`data/p28/hmmscan_L*.tsv`).
4. **No catalytic residues.** Aligned to human ODC, none places a residue at K69 or C360.
5. **Their E-values are borderline (5e-7 to 8e-6) and inflated.** The scan uses no low-complexity filter; BLAST's
   default SEG masking would hide such matches.

## The two loci you asked about, characterised

From `results/p28_characterise.tsv`; Pfam from EBI hmmscan, kept in `data/p28/hmmscan_asked_*.tsv`.

| | NBIV01000020.1 @93,405–93,704 | NBIV01000040.1 @46,888–47,757 |
|---|---|---|
| gene it lies in | **the fusion A0A2V3IZY9** (L1, 100 %) | **A0A2V3IW11, DAPDC-like** (L5, 100 %) |
| reading frame around it (stop to stop) | +3, nt 91,509–93,710, 734 aa: the fusion plus 4 aa upstream of its start | +1, 491 aa: the 427-aa protein plus 64 aa of in-frame sequence upstream of the annotated start |
| nearest decarboxylase reference | human ODC P11926, 28.6 % over 287 | ***Arabidopsis* DAPDC1 Q949X7, 58.2 % over 411** |
| Pfam (EBI hmmscan) | PF01536 SAM_decarbox 28–351 (E 2.6e-81); PF02784 408–508 (E 3.5e-4); PF00278 85–710 (E 1.6e-8) | PF02784 Orn_Arg_deC_N 111–359 (E 1.9e-48); PF00278 106–447 (E 2.9e-21); PF01168 Ala_racemase_N 110–318 (E 4.4e-5) |
| residue at human ODC K69 (PLP lysine) | **R** (frame position 433 = fusion residue 429): **lost**, the known K69R (p9) | **K** (frame 137 = protein residue 73): **kept** |
| residue at human ODC C360 (catalytic Cys) | **C** (frame 684 = fusion 680): kept | **C** (frame 420 = protein 356): **kept** |
| meaning | Your 31.4 % hit is the last ~100 residues of the fusion's ODC half. | Your ADC hit is the shared PLP-binding barrel of an intact DAPDC (both catalytic residues present), not an ADC. |

The residue reads agree with p17, which put A0A2V3IW11's K69 at protein position 73 and C360 at 356.

## Method and its limits

- **Queries:**
  - the five *G. chorda* proteins (p10 UniParc cache);
  - human ODC P11926 (`data/references/decarboxylases.fasta`);
  - the *G. gracilis* ADC (`data/p27/adc_query_Gracilaria_gracilis_UPI00403B44F3.fasta`).
- **Search:**
  - **Seeding:** six-frame translation, then exact 4-mer seeds, kept only when two fall on the same diagonal within
    40 aa (BLAST-style two-hit).
  - **Alignment:** Smith-Waterman (BLOSUM62, gaps 11/1) on each seed window ± 400 aa.
  - **E-value:** Karlin-Altschul (λ 0.267, K 0.041; search space = query length × 184.4 M translated residues).
  - **Thresholds:** E ≤ 1e-5 significant, ≤ 0.01 weak. Hits within 300 nt on the same strand were merged into loci.
- **Assignment rule:** a locus is named after a *G. chorda* protein only if that protein's own query aligns there at
  ≥ 98 %. All five matched at 100 % over their full length, so no gene is split by introns or contig ends.
- **Artifact rule:** "low-complexity artifact" = unassigned, hit by one query only, and GAVR ≥ 50 % or a stop codon
  in the aligned segment. I set this rule after seeing the four loci, so the evidence for each is listed in the
  table, not just the label.
- **Nearest reference:** Smith-Waterman score against the 14 decarboxylases in `data/references/decarboxylases.fasta`
  plus *Selenomonas* LDC/ODC, *Phlegmariurus* LDC2 and *Arabidopsis* DAPDC1 (`data/p10/extra_refs.json`).
- **Limits:**
  - **Less sensitive than tblastn.** Seeds must be two *exact* 4-mers, whereas BLAST uses scored 3-mer
    neighbourhoods, so very divergent homologues (below about 25 % identity) could be missed. Your manual BLAST
    runs, which are fully sensitive, found nothing outside these loci, which supports the result.
  - **No composition adjustment or SEG masking**, hence the low-complexity hits, all handled above.
  - **One assembly only.** The second, near-identical assembly NFUL01 (p27) was not scanned here.
  - **A gene in an assembly gap would be invisible** to any search of this assembly.

**Two fixes were made during this task; the numbers above come from the corrected run.**
- **First version: true hits thrown away.** Its two-hit rule required consecutive seeds on a diagonal to be at
  least 4 aa apart. On a true match consecutive seeds are 1 aa apart, so every real hit was discarded.
- **First version: weak confidence measure.** It scored hits by a z-score against 20 shuffles of the window, which
  let through about 100 random loci (WD40, kinase and transposase fragments).
- **Fix:** the rule was changed to require only distinct seeds, and confidence was switched to the E-value above.
  The whole scan was rerun (about 45 min) and the first run's hmmscan cache was deleted.

## Files written

- `scripts/p28_loci.py`, `scripts/p28_annotate.py`
- `results/p28_hits.tsv`: every hit with contig, nt start/end, frame, identity, E-value, GAVR %, stops, locus and
  assignment
- `results/p28_loci.tsv`: the locus table
- `results/p28_characterise.tsv`: unassigned loci and the two asked coordinates (ORF protein, nearest reference,
  Pfam, K69/C360)
- `data/p28/`: hmmscan inputs (`*.fasta`) and outputs (`*.tsv`) for each characterised region; `weak_check.txt`
- `results/p28_report.md`
