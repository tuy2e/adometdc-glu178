"""p39 item E (1_reports/CLAUDE_CODE_QUEUE_3.md): sensitivity floor of the p28 scanner (scripts/p28_loci.py).

STAGE 1 (run once, ~45 min): p28_loci.main() is run UNCHANGED (imported; only its module paths are redirected so no
committed file is touched: GENOME -> data/p39/genome_plus_plants.fna, RES -> data/p39/p28_run/, DATA (hmmscan cache)
-> data/p39/p28_data/). Same 7 queries, same seeding, same Smith-Waterman, same E-value formula and thresholds
(E <= 1e-5 significant, <= 0.01 weak). The genome is the full NBIV01 plus the 12 p38a test proteins, each
back-translated (p38a's codon table) as its own contig PLANT_<acc> flanked by 300 N.

STAGE 2 (analysis):
  Why one run is exact: main() aligns every two-hit-seeded window of every contig/frame independently (no ranking,
  no cap). The only quantity shared across contigs is the search space in E = K * qlen * total_aa * exp(-lambda*S).
  So each planted contig's hits are the same as in a one-plant-at-a-time run; their E-values are recomputed from
  sw_score with total_aa = (NBIV01 minus NBIV01000020.1) + that one plant, i.e. the queue's background. The run's own
  total is larger, so no hit that is significant at the smaller total can have been dropped at E > 0.01.
  CONTROLS, first:
    C1 positive: planted A0A2V3IZY9 (a p28 query) must be called (significant hit) by its own query at 100 %.
    C2 second positive: the four committed P11926 hits (results/p28_hits.tsv: NBIV01000025.1 45.7 %,
       NBIV01000196.1 28.5 %, NBIV01000040.1 27.2 %, NBIV01000020.1 28.6 %) must be reproduced: same contig, frame,
       nt coordinates, query span, aligned columns, identity and SW score; E recomputed with p28's own total
       (184,355,232 aa) must equal the committed value. If C2 fails the harness is wrong: stop.
    C3 negative: planted P00558 (human PGK1) must not be called by any query.
  Main result: per planted protein and per query, best hit on that plant (identity, E at the single-plant total,
  significant or not); for query/plant pairs with no reported hit, identity from p28's own aligner (local SW) is
  given for reference. Plant called = significant by at least one query.

Run:  py -3.12 p39_p28_sensitivity.py           (stage 1 if data/p39/p28_run/p28_hits.tsv is missing, then stage 2)
Writes data/p39/*, results/p39_p28_sensitivity.tsv (only if all three controls pass)
"""
import csv
import math
import sys
from pathlib import Path

from Bio import SeqIO

import p27_genome_scan as S
import p28_loci as P
import p38a_scanner_sensitivity as A

sys.stdout.reconfigure(encoding="utf8")
ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "p39"
OUT.mkdir(parents=True, exist_ok=True)
RUN = OUT / "p28_run"
NATIVE = "NBIV01000020.1"
P28_TOTAL = 184_355_232          # printed by the committed p28 run ("NBIV01: 1211 contigs ... (184,355,232 aa)")
TESTS = [t[0] for t in A.TESTS]  # same 12 proteins, same order as p38a
C2_EXPECT = {"NBIV01000025.1": 45.7, "NBIV01000196.1": 28.5, "NBIV01000040.1": 27.2, "NBIV01000020.1": 28.6}


def read(p):
    with open(p, encoding="utf8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(p, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(p, "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(p, flush=True)


def aa_total(seq):
    return sum(len(p) for _, p in S.translate(seq))


def stage1(seqs):
    fa = OUT / "genome_plus_plants.fna"
    with open(fa, "w", encoding="utf8") as fh:
        for r in SeqIO.parse(P.GENOME, "fasta"):
            fh.write(f">{r.id}\n{str(r.seq)}\n")
        for acc in TESTS:
            nt = "".join(A.CODON[a] for a in seqs[acc]) + "TAA"
            fh.write(f">PLANT_{acc}\n{'N' * 300}{nt}{'N' * 300}\n")
    RUN.mkdir(exist_ok=True)
    (OUT / "p28_data").mkdir(exist_ok=True)
    P.GENOME, P.RES, P.DATA = fa, RUN, OUT / "p28_data"
    P.main()


def ev(score, qlen, total):
    return P.KAPPA * qlen * total * math.exp(-P.LAMBDA * score)


def main():
    seqs = A.sequences()
    if not (RUN / "p28_hits.tsv").exists():
        stage1(seqs)
    hits = read(RUN / "p28_hits.tsv")
    Q = P.queries()
    genome = {r.id: str(r.seq) for r in SeqIO.parse(OUT / "genome_plus_plants.fna", "fasta")}
    total_run = sum(aa_total(s) for s in genome.values())
    native_aa = aa_total(genome[NATIVE])
    nbiv = sum(aa_total(s) for k, s in genome.items() if not k.startswith("PLANT_"))
    bg_total = nbiv - native_aa
    print(f"run total {total_run:,} aa; NBIV01 alone {nbiv:,} (p28 printed {P28_TOTAL:,}); native contig {native_aa:,}; "
          f"background {bg_total:,}", flush=True)

    # ---------------- C2: the four committed P11926 hits
    committed = [h for h in read(ROOT / "results" / "p28_hits.tsv") if h["query"] == "P11926"]
    keys = ("contig", "frame", "nt_start", "nt_end", "query_from", "query_to", "aligned_cols", "identity_pct", "sw_score")
    c2 = []
    for c in committed:
        m = [h for h in hits if h["query"] == "P11926" and h["contig"] == c["contig"] and h["frame"] == c["frame"]]
        same = [h for h in m if all(h[k] == c[k] for k in keys)]
        e_re = float(f"{ev(float(same[0]['sw_score']), int(same[0]['query_len']), nbiv):.2g}") if same else None
        ok = bool(same) and e_re == float(c["evalue"]) and float(c["identity_pct"]) == C2_EXPECT[c["contig"]]
        c2.append({"contig": c["contig"], "committed_identity": c["identity_pct"], "committed_E": c["evalue"],
                   "rerun_identity": same[0]["identity_pct"] if same else (m[0]["identity_pct"] if m else "no hit"),
                   "rerun_score": same[0]["sw_score"] if same else "", "rerun_E_at_p28_total": e_re,
                   "all_fields_identical": bool(same), "PASS": ok})
    c2_ok = len(c2) == 4 and all(r["PASS"] for r in c2) and nbiv == P28_TOTAL
    # whole-table reproduction (information only): committed hits on NBIV01 contigs found again with same score
    allc = read(ROOT / "results" / "p28_hits.tsv")
    idx = {(h["query"], h["contig"], h["frame"], h["nt_start"], h["nt_end"], h["sw_score"]) for h in hits}
    n_rep = sum((h["query"], h["contig"], h["frame"], h["nt_start"], h["nt_end"], h["sw_score"]) in idx for h in allc)

    # ---------------- per plant, per query
    plant_hits = {}
    for h in hits:
        if h["contig"].startswith("PLANT_"):
            acc = h["contig"][6:]
            e1 = ev(float(h["sw_score"]), int(h["query_len"]), bg_total + aa_total(genome[h["contig"]]))
            r = dict(h, E_single_plant=float(f"{e1:.2g}"), significant_single_plant=e1 <= P.E_SIG)
            k = (acc, h["query"])
            if k not in plant_hits or float(h["sw_score"]) > float(plant_hits[k]["sw_score"]):
                plant_hits[k] = r
    al = P.aligner()
    rows = []
    for acc in TESTS:
        s = seqs[acc]
        for qn, qs in Q.items():
            h = plant_hits.get((acc, qn))
            if h:
                rows.append({"plant": acc, "plant_len": len(s), "query": qn, "hit": True,
                             "identity_pct": float(h["identity_pct"]), "aligned_cols": int(h["aligned_cols"]),
                             "query_span": f"{h['query_from']}-{h['query_to']}", "sw_score": float(h["sw_score"]),
                             "E_single_plant": h["E_single_plant"], "called": h["significant_single_plant"],
                             "identity_source": "p28 hit row"})
            else:
                a = al.align(qs, s)[0]
                pairs = [(i, j) for (q0, q1), (t0, t1) in zip(*a.aligned) for i, j in zip(range(q0, q1), range(t0, t1))]
                idn = round(100 * sum(qs[i] == s[j] for i, j in pairs) / len(pairs), 1) if pairs else 0.0
                rows.append({"plant": acc, "plant_len": len(s), "query": qn, "hit": False, "identity_pct": idn,
                             "aligned_cols": len(pairs), "query_span": "", "sw_score": a.score,
                             "E_single_plant": float(f"{ev(a.score, len(qs), bg_total + aa_total(genome['PLANT_' + acc])):.2g}"),
                             "called": False, "identity_source": "no reported hit; local SW of query vs plant (reference only)"})
    called = {acc: any(r["called"] for r in rows if r["plant"] == acc) for acc in TESTS}
    c1 = next((r for r in rows if r["plant"] == "A0A2V3IZY9" and r["query"] == "A0A2V3IZY9"), {})
    c1_ok = bool(c1.get("called")) and c1.get("identity_pct") == 100.0
    c3_ok = not called["P00558"]
    status = [f"C1 positive (planted A0A2V3IZY9 called by its own query at 100 %): {'PASSED' if c1_ok else 'FAILED'} "
              f"({c1.get('identity_pct')} %, E {c1.get('E_single_plant')})",
              f"C2 second positive (4 committed P11926 hits reproduced; NBIV01 total {nbiv:,} vs p28 {P28_TOTAL:,}): "
              f"{'PASSED' if c2_ok else 'FAILED'}"] + [f"   {r}" for r in c2] + \
             [f"C3 negative (P00558 not called): {'PASSED' if c3_ok else 'FAILED'}",
              f"info: {n_rep} of {len(allc)} committed p28_hits.tsv rows re-found with identical contig/frame/coords/score"]
    (OUT / "CONTROL_STATUS.txt").write_text("\n".join(status) + "\n", encoding="utf8")
    print("\n".join(status), flush=True)
    write(OUT / "all_plant_query_rows_including_controls.tsv", rows)
    if not c2_ok:
        print("C2 FAILED: the harness does not reproduce p28 - stopping; no result written", flush=True)
        return
    if not (c1_ok and c3_ok):
        print("a control failed - no result written", flush=True)
        return
    write(ROOT / "results" / "p39_p28_sensitivity.tsv", rows)


if __name__ == "__main__":
    main()
