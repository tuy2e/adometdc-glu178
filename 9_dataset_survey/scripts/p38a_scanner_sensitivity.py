"""p38 item A: sensitivity of the p27 genome scanner (scripts/p27_genome_scan.py) as a function of protein identity.

Queue: 1_reports/CLAUDE_CODE_QUEUE_2.md item A. The scanner is used exactly as p27 ran it: query A0A2V3IZY9
(S.query_seq()), exact 5-mer seeds, windows ranked by distinct query 5-mers, only the top S.TOP (= 15) windows aligned
(Smith-Waterman, BLOSUM62 11/1 via S.align).

Background genome: NBIV01 (GCA_003194525.1) with the native fusion contig NBIV01000020.1 removed, so the only
fusion-identical sequence is the one planted. Each test protein (real sequences only, no mutation) is back-translated
(one fixed codon per amino acid; the scanner works on the translation, so codon choice does not affect it) and
planted, one at a time, as an extra single-exon contig (best case: no introns, one contig).
Because windows are per sequence and frame, scanning 'background + planted contig' gives exactly the background
windows plus the planted contig's windows; the background is therefore scanned once.

CALLING RULE (fixed before the run):
  called = the planted window would be aligned by p27 (worst-case rank <= TOP among background + planted windows,
           ties with background counted against the plant) AND its SW score > THRESH, where THRESH is the highest
           SW score among the background windows that p27 would align (top TOP of the background).
Positive control: A0A2V3IZY9 (100 %) must be called. Negative control: human PGK1 P00558 (417 aa, a kinase, not a
decarboxylase) must NOT be called. If either control fails, no sensitivity table is written.
Identity of each test protein to the query = S.align identity (identical / aligned columns), the same number p27
reports.

Run:  py -3.12 p38a_scanner_sensitivity.py
Writes data/p38a/*, results/p38a_scanner_sensitivity.tsv (only if both controls pass)
"""
import csv
import json
import sys
import urllib.request
from pathlib import Path

from Bio import SeqIO

import p27_genome_scan as S
import p28_loci as P

sys.stdout.reconfigure(encoding="utf8")
D = S.ROOT / "data" / "p38a"
D.mkdir(parents=True, exist_ok=True)
ACC = "GCA_003194525.1"
NATIVE = "NBIV01000020.1"
UA = {"User-Agent": "adometdc-dataset-survey/1.0"}
CODON = {"A": "GCC", "R": "CGC", "N": "AAC", "D": "GAC", "C": "TGC", "Q": "CAG", "E": "GAG", "G": "GGC", "H": "CAC",
         "I": "ATC", "L": "CTG", "K": "AAG", "M": "ATG", "F": "TTC", "P": "CCC", "S": "AGC", "T": "ACC", "W": "TGG",
         "Y": "TAC", "V": "GTG", "X": "NNN", "U": "TGA"}
# (id, description) - sequences are read from the repo files named in 'source'
TESTS = [("A0A2V3IZY9", "POSITIVE CONTROL: the query itself (G. chorda fusion)", "p10 cache"),
         ("UPI00403BC8E0", "Agarophyton chilense AdoMetDC-ODC fusion", "p10 cache"),
         ("UPI00403B59D6", "Gracilaria gracilis AdoMetDC-ODC fusion", "p10 cache"),
         ("P07805", "ODC, Trypanosoma brucei", "references"),
         ("O50657", "lysine/ornithine decarboxylase, Selenomonas ruminantium", "extra_refs"),
         ("P11926", "ODC, human", "references"),
         ("A0A2V3IYX3", "G. chorda standalone ODC-family (also native in this genome, NBIV01000025.1)", "p17"),
         ("A0A9C7PSP6", "Galdieria partita standalone ODC", "p17"),
         ("A0A9C7Q3X8", "Galdieria partita standalone ODC", "p17"),
         ("P93351", "ODC 1B, tobacco", "references"),
         ("P08432", "ODC, yeast", "references"),
         ("P00558", "NEGATIVE CONTROL: human phosphoglycerate kinase 1 (not a decarboxylase)", "UniProt")]


def sequences():
    out = {}
    cache = json.loads(next((S.ROOT / "data/p10").glob("uniparc__feature_id_PF01536_*.json")).read_text(encoding="utf8"))
    for e in cache:
        for a in [e["uniParcId"]] + (e.get("uniProtKBAccessions") or []):
            out[a] = e["sequence"]["value"]
    for r in SeqIO.parse(S.ROOT / "data/references/decarboxylases.fasta", "fasta"):
        out[r.id.split("|")[1]] = str(r.seq)
    for a, (_, s) in P.reference_set().items():
        out.setdefault(a, s)
    for f in (S.ROOT / "data/p17_standalone").glob("*.json"):
        d = json.loads(f.read_text(encoding="utf8"))
        e = d.get("entry", d)
        if (e.get("sequence") or {}).get("value"):
            out[f.stem] = e["sequence"]["value"]
    neg = D / "P00558.fasta"
    if not neg.exists():
        neg.write_bytes(urllib.request.urlopen(urllib.request.Request(
            "https://rest.uniprot.org/uniprotkb/P00558.fasta", headers=UA), timeout=60).read())
    out["P00558"] = "".join(neg.read_text().split("\n")[1:])
    return out


def main():
    q = S.query_seq()
    seqs = sequences()
    # background = NBIV01 without the native fusion contig
    bg_fa = D / "background" / f"{ACC}.fna"
    bg_fa.parent.mkdir(exist_ok=True)
    if not bg_fa.exists():
        SeqIO.write((r for r in SeqIO.parse(S.ROOT / "data/p27/genomes" / f"{ACC}.fna", "fasta") if r.id != NATIVE),
                    bg_fa, "fasta")
    S.GEN = bg_fa.parent
    bg = S.scan(ACC, q)                                    # sorted by distinct 5-mers, descending
    print(f"background: {len(bg)} windows; top {S.TOP} distinct 5-mer counts {[w[0] for w in bg[:S.TOP]]}", flush=True)
    bg_rows = []
    for nseed, sid, frame, p0, p1, prot in bg[:S.TOP]:
        lo, hi = max(0, p0 - 400), min(len(prot), p1 + 400)
        sc, i, cols, qc, tc, _ = S.align(q, prot[lo:hi])
        bg_rows.append({"scaffold": sid, "frame": frame, "distinct_5mers": nseed, "sw_score": sc,
                        "identity_pct": round(100 * i / cols, 1) if cols else "", "aligned_cols": cols,
                        "query": f"{qc[0]}-{qc[1]}"})
        print(f"  bg {sid} {frame} 5mers={nseed} score={sc:.0f} id={bg_rows[-1]['identity_pct']} cols={cols}", flush=True)
    thresh = max(r["sw_score"] for r in bg_rows)
    kth = bg[S.TOP - 1][0]                                # 5-mer count of the 15th background window
    print(f"THRESH (max background SW among aligned windows) = {thresh:.0f}; 15th background window has {kth} 5-mers",
          flush=True)
    with open(D / "background_top_windows.tsv", "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, list(bg_rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(bg_rows)

    rows = []
    for acc, desc, src in TESTS:
        s = seqs[acc]
        sc_q, i_q, cols_q, qc_q, _, part = S.align(q, s)
        ident = round(100 * i_q / cols_q, 1) if cols_q else 0.0
        pdir = D / "plants" / acc
        pdir.mkdir(parents=True, exist_ok=True)
        nt = "".join(CODON[a] for a in s) + "TAA"
        (pdir / f"PLANT_{acc}.fna").write_text(f">PLANT_{acc}\n{'N' * 300}{nt}{'N' * 300}\n", encoding="utf8")
        S.GEN = pdir
        pw = S.scan(f"PLANT_{acc}", q)
        if pw:
            nseed, sid, frame, p0, p1, prot = pw[0]
            lo, hi = max(0, p0 - 400), min(len(prot), p1 + 400)
            sc, i, cols, qc, tc, _ = S.align(q, prot[lo:hi])
            better = sum(1 for w_ in bg if w_[0] > nseed)
            ties = sum(1 for w_ in bg if w_[0] == nseed)
            best_rank, worst_rank = better + 1, better + ties + 1
            aligned = worst_rank <= S.TOP
            called = aligned and sc > thresh
        else:
            nseed = sc = cols = 0
            best_rank = worst_rank = ""
            i = 0
            aligned = called = False
        r = {"protein": acc, "description": desc, "source": src, "length": len(s),
             "identity_to_query_pct": ident, "aligned_cols_to_query": cols_q, "full_SW_score_to_query": sc_q,
             "ODC_part_identity_pct": round(100 * part["ODC"][0] / part["ODC"][1], 1) if part["ODC"][1] else "",
             "planted_distinct_5mers": nseed, "rank_best": best_rank, "rank_worst": worst_rank,
             "would_be_aligned_by_p27": aligned, "planted_window_SW": sc, "threshold_SW": thresh, "CALLED": called}
        rows.append(r)
        print(f"{acc:14s} id {ident:5.1f}% ({cols_q} cols)  5mers {nseed:4d} rank {best_rank}-{worst_rank}  "
              f"SW {sc:.0f} vs {thresh:.0f}  -> {'CALLED' if called else 'not called'}   [{desc}]", flush=True)
    pos = next(r for r in rows if r["protein"] == "A0A2V3IZY9")
    neg = next(r for r in rows if r["protein"] == "P00558")
    ok = pos["CALLED"] and not neg["CALLED"]
    msg = (f"positive control A0A2V3IZY9: {'called' if pos['CALLED'] else 'NOT called'}; negative control P00558: "
           f"{'CALLED (fail)' if neg['CALLED'] else 'not called'} -> {'PASSED' if ok else 'FAILED'}")
    (D / "CONTROL_STATUS.txt").write_text(msg + "\n", encoding="utf8")
    print(msg, flush=True)
    with open(D / "all_rows_including_controls.tsv", "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    if ok:
        rows.sort(key=lambda r: -r["identity_to_query_pct"])
        with open(S.ROOT / "results" / "p38a_scanner_sensitivity.tsv", "w", encoding="utf8", newline="") as fh:
            w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        print(S.ROOT / "results" / "p38a_scanner_sensitivity.tsv", flush=True)


if __name__ == "__main__":
    main()
