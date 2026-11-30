"""p31 item 5: best protein-level identity to the G. chorda fusion A0A2V3IZY9 in three unannotated Gracilaria genomes.

Uses scripts/p27_genome_scan.py unchanged (download via NCBI Datasets, six-frame translation, exact 5-mer seeds,
top TOP windows by distinct 5-mers, Smith-Waterman BLOSUM62 11/1). Genomes are cached in data/p31_gracilaria/genomes/
(S.GEN redirected); results/p27_genome_scan.tsv is not touched.

POSITIVE CONTROL FIRST: NBIV01 (GCA_003194525.1) must return A0A2V3IZY9 at 100 % over 1-730 on NBIV01000020.1.
If it does not, the Gracilaria genomes are not scanned.
Exact 5-mer seeding is insensitive at low identity, so a weak/no result means "nothing found above roughly the
identity at which 5-mers are still shared", not "absent".

Per genome: every one of the top TOP windows is aligned and written; the per-genome summary takes the best window by
SW score and also sums the non-overlapping query coverage of all windows >= 50 % identity (exons of one gene).

Run:  py -3.12 p31_gracilaria_genomes.py
Writes data/p31_gracilaria/p31_gracilaria_scan.tsv, data/p31_gracilaria/CONTROL_STATUS.txt
"""
import csv
import sys

import p27_genome_scan as S

sys.stdout.reconfigure(encoding="utf8")
OUT = S.ROOT / "data" / "p31_gracilaria"
S.GEN = OUT / "genomes"
S.GEN.mkdir(parents=True, exist_ok=True)
CONTROL = "GCA_003194525.1"
GENOMES = {"GCA_049174655.1": "Gracilaria salicornia", "GCA_042902725.1": "Gracilaria parvispora",
           "GCA_990207023.1": "Gracilaria bursa-pastoris"}


def run(acc, org, q):
    if acc == CONTROL:
        S.GEN = S.ROOT / "data" / "p27" / "genomes"       # already downloaded in p27
    else:
        S.GEN = OUT / "genomes"
    ws = S.scan(acc, q)
    rows = []
    for rank, (nseed, sid, frame, p0, p1, prot) in enumerate(ws[:S.TOP], 1):
        lo, hi = max(0, p0 - 400), min(len(prot), p1 + 400)
        score, ident, cols, qcov, tcov, part = S.align(q, prot[lo:hi])
        r = {"assembly": acc, "organism": org, "rank": rank, "scaffold": sid, "frame": frame,
             "distinct_query_5mers": nseed, "query_from": qcov[0], "query_to": qcov[1], "aligned_cols": cols,
             "identity_pct": round(100 * ident / cols, 1) if cols else "", "sw_score": score,
             "frame_aa_from": lo + tcov[0] + 1, "frame_aa_to": lo + tcov[1]}
        for k, (i_, c_) in part.items():
            r[f"{k}_identity_pct"] = round(100 * i_ / c_, 1) if c_ else ""
            r[f"{k}_cols"] = c_
        rows.append(r)
        print(f"  {acc} #{rank} {sid} {frame} 5mers={nseed} q {qcov[0]}-{qcov[1]} cols={cols} id={r['identity_pct']}% "
              f"score={score:.0f} | AdoMetDC {r['AdoMetDC_identity_pct']} linker {r['linker_identity_pct']} "
              f"ODC {r['ODC_identity_pct']}", flush=True)
    print(f"  {acc}: {len(ws)} windows with >= 3 seed hits", flush=True)
    return rows


def main():
    q = S.query_seq()
    rows = run(CONTROL, "Gracilariopsis chorda (control)", q)
    b = rows[0] if rows else {}
    ok = (b.get("scaffold") == "NBIV01000020.1" and b.get("identity_pct") == 100.0 and b.get("query_from") == 1
          and b.get("query_to") == 730)
    msg = (f"{'PASSED' if ok else 'FAILED'}: control best window {b.get('scaffold')} {b.get('frame')} query "
           f"{b.get('query_from')}-{b.get('query_to')} identity {b.get('identity_pct')} %")
    (OUT / "CONTROL_STATUS.txt").write_text(msg + "\n", encoding="utf8")
    print(msg, flush=True)
    if ok:
        for acc, org in GENOMES.items():
            rows += run(acc, org, q)
    else:
        print("control failed - Gracilaria genomes not scanned", flush=True)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(OUT / "p31_gracilaria_scan.tsv", "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(OUT / "p31_gracilaria_scan.tsv", flush=True)


if __name__ == "__main__":
    main()
