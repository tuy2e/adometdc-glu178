"""p27 part 3, follow-up: is the G. chorda fusion region present in the 'G. lemaneiformis' assembly NFUL01?

For the G. chorda contig carrying the fusion (NBIV01000020.1; fusion at nt 91,521-93,710, frame +3, from
results/p27_genome_scan.tsv) and a control contig: every canonical 25-mer of the contig is checked against all
canonical 25-mers of GCA_003346895.1 (NFUL01). Reported per 5-kb window: % of the window's 25-mers found exactly.
Same-species DNA gives ~100 %; a congener at ~80-90 % nucleotide identity gives far less (a 25-mer survives
only if 25 bases in a row are identical); absence of the region gives ~0 %.

Run:  py -3.12 p27_flank_check.py
Writes results/p27_flank_check.tsv
"""
import csv
import sys

import numpy as np
from Bio import SeqIO

import p27_genome_scan as S

sys.stdout.reconfigure(encoding="utf8")
K = 25
WIN = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
CONTIGS = {"NBIV01000020.1": "fusion contig (fusion at 91,521-93,710)"}


def kmers(seq):
    """canonical 2-bit 25-mers (uint64) and their start positions; k-mers with N are dropped."""
    s = np.frombuffer(seq.upper().encode(), dtype=np.uint8)
    b = S.NT[s].astype(np.uint64)           # T=0 C=1 A=2 G=3, other=4
    n = len(b) - K + 1
    if n <= 0:
        return np.zeros(0, np.uint64), np.zeros(0, np.int64)
    bad = np.convolve((b == 4).astype(np.int64), np.ones(K, np.int64), "valid") > 0
    b = np.where(b == 4, 0, b)
    f = np.zeros(n, np.uint64)
    r = np.zeros(n, np.uint64)
    # complement in this coding: T(0)<->A(2), C(1)<->G(3)
    comp = np.where(b == 0, 2, np.where(b == 2, 0, np.where(b == 1, 3, 1))).astype(np.uint64)
    for j in range(K):
        f = (f << np.uint64(2)) | b[j:j + n]
        r = r | (comp[j:j + n] << np.uint64(2 * j))
    can = np.minimum(f, r)
    keep = ~bad
    return can[keep], np.nonzero(keep)[0]


def main():
    ch = {r.id: str(r.seq) for r in SeqIO.parse(S.GEN / "GCA_003194525.1.fna", "fasta")}
    contigs = dict(CONTIGS)
    q ={k: kmers(ch[k]) for k in contigs}
    allq = np.unique(np.concatenate([v[0] for v in q.values()]))
    seen = np.zeros(len(allq), dtype=bool)
    for n, rec in enumerate(SeqIO.parse(S.GEN / "GCA_003346895.1.fna", "fasta"), 1):
        km, _ = kmers(str(rec.seq))
        i = np.searchsorted(allq, km)
        i[i == len(allq)] = 0
        seen[i[allq[i] == km]] = True
        if n % 3000 == 0:
            print(f"  NFUL01: {n} scaffolds", flush=True)
    found = allq[seen]
    rows = []
    for cid, desc in contigs.items():
        km, pos = q[cid]
        hit = np.isin(km, found)
        L = len(ch[cid])
        for w0 in range(0, L, WIN):
            m = (pos >= w0) & (pos < w0 + WIN)
            if m.sum() == 0:
                continue
            pct = 100 * hit[m].mean()
            rows.append({"contig": cid, "what": desc, "window_from": w0 + 1, "window_to": min(L, w0 + WIN),
                         "kmers": int(m.sum()), "pct_found_in_NFUL01": round(pct, 1),
                         "contains_fusion": w0 < 93710 and w0 + WIN > 91521})
            print(f"{cid} {w0 + 1:>7}-{min(L, w0 + WIN):<7} {pct:5.1f} %{'  <- fusion' if rows[-1]['contains_fusion'] else ''}",
                  flush=True)
        print(f"{cid}: whole contig {100 * hit.mean():.1f} % of 25-mers found", flush=True)
    with open(S.RES / "p27_flank_check.tsv", "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(S.RES / "p27_flank_check.tsv")


if __name__ == "__main__":
    main()
