# p31 item 1 — junction transcript evidence for the seven intron-in-linker fusions

## STOPPED: the positive control failed. No results are reported.

**What failed.**
- The *Klebsormidium* control query never ran to completion through the NCBI BLAST URL API:
  - query `data/p22_tblastn_queries/02_Klebsormidium_nitens_A0A1Y1HLG4.txt`, 225 aa;
  - tblastn against `tsa_nt` with `ENTREZ_QUERY="Klebsormidium"[ORGN]`;
  - submitted 30 Nov 2026 12:16:27 as **RID GVBVBTKD016**;
  - NCBI's own time estimate was RTOE 3 s;
  - polled every 60 s for 60 minutes, and the status was `WAITING` every time (the last poll was at t = 3,619 s).
- The script's 60-minute limit then stopped item 1, as the queue requires.
- **None of the seven species queries was submitted.** No result exists, and none is implied.

**Why (most likely).** This is the same failure p15 hit:
- `data/p22_tblastn_queries/README.md` records that restricting `tsa_nt` with `ENTREZ_QUERY` through the URL
  API "left searches waiting for over 50 minutes".
- `data/p15_blast_raw/` is still empty. That pipeline never produced a result either.
- The web form, which the user used for the successful control (RID G9RH0YUR014, `data/p25_blast_results/`),
  restricts TSA a different way, through its organism box. It reported "tsa (3 databases)", not `tsa_nt` with
  an Entrez filter.

So the URL-API route as specified does not work for organism-restricted TSA searches. **This is a pipeline
failure. It says nothing about the seven fusions.**

**What the control should have returned.** Per the queue and RID G9RH0YUR014, full-length single-HSP hits on:
- JO257453.1 (100 %);
- GBSO01022698.1 (100 %);
- GFXY01006605.1 (78.8 %).

These are three TSA projects.

## What was done before the stop (inputs only — not results)

The seven junction queries were built by the p14/p22 recipe: the last 60 aa of the AdoMetDC Pfam match, the
whole linker, and the first 60 aa of the PLP match. They are saved in
`data/p31_blast/p31_junction_queries.fasta`, with the control first.

- **Sequences** come from the UniParc cache, as the queue specifies.
- **Boundaries** come from `results/p7_linkers.tsv`.
  - The queue says the Pfam spans are in `results/p10_all_fusions.tsv`. That file has no span columns.
  - p7 is what p14 and p22 used.
- For all seven, the p7 boundaries equal the cache's own Pfam spans exactly: PF01536 end = AdoMetDC end, and
  PF02784 start = PLP start.
- Each cached sequence was checked against p7's linker sequence, and they matched.

| fusion | species | protein | query (AdoMetDC / linker / PLP) |
|---|---|---|---|
| A0AAV8UZF7 | *Rhodosorus marinus* | 809 aa | 244 aa (60 / 124 / 60) |
| A0AAW1PYA1 | *Myrmecia bisecta* | 831 aa | 301 aa (60 / 181 / 60) |
| A0A2P6V5T4 | *Micractinium conductrix* | 886 aa | 257 aa (60 / 137 / 60) |
| A0AAD9ING6 | *Prototheca wickerhamii* | 694 aa | 252 aa (60 / 132 / 60) |
| A0AAW1T1C3 | *Apatococcus fuscideae* | 727 aa | 161 aa (60 / 41 / 60) |
| A0AAW1STH3 | *Apatococcus fuscideae* | 411 aa | 190 aa (60 / 70 / 60) |
| A0A0G4EYD2 | *Vitrella brassicaformis* | 1,029 aa | 322 aa (60 / 202 / 60) |

## Not done

- No species search, no SRA check, no results table. All of this is blocked by the failed control.
- **Contact email:** queue rule 4 asks for one in the BLAST requests. I did not send it, because of your
  standing rule (no email or personal identifier in API requests). Only `TOOL=adometdc-dataset-survey` was
  sent. I don't know whether this contributed. p15 sent neither and hung the same way, so it is unlikely to be
  the cause. Flagged for you to decide.
- The RID was saved (`data/p31_blast/p31j_CONTROL_A0A1Y1HLG4__Klebsormidium.rid`). If NCBI finishes it later, it
  can be fetched within about 36 h, but it was not re-checked.
- Options, for you to choose. None was run.
  - (a) Run the eight queries yourself on the web form, as for p25. Control first; the queries are in the
    FASTA above.
  - 💡 Claude's suggestion (not Marc's protocol), mentioned only:
    - (b) Download each species' TSA sets from ENA and scan them locally with the p28 scanner, using the same
      *Klebsormidium* control.
    - (c) Retry the URL API with `DATABASE=tsa_nt` and no Entrez filter, filtering hits by organism afterwards.
      That is slow over all of TSA.

## Effect on existing claims

None. The seven fusions remain exactly as `trackB_fusion_validation.md` describes them: intron in the linker,
with no junction transcript evidence. No file changed.
