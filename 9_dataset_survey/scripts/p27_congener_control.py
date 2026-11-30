"""p27 part 3, control: how close is the 'G. lemaneiformis' assembly (NFUL01, GCA_003346895.1) to G. chorda?

1. The fusion hit (best window of p27_genome_scan.py) is re-aligned and every mismatch listed, and the scaffold
   end / stop codons after the hit are reported (why the alignment stops where it does).
2. Four other G. chorda proteins from the same pathway (the three PLP decarboxylases and the agmatine
   iminohydrolase, sequences from the p10 UniParc cache) are scanned against NFUL01 in 6 frames the same way;
   the best window per protein is aligned and its identity reported.

Run:  py -3.12 p27_congener_control.py
Writes results/p27_congener_control.tsv
"""
import csv
import json
import sys

import numpy as np
from Bio import SeqIO

import p27_genome_scan as S

sys.stdout.reconfigure(encoding="utf8")
QUERIES = {"A0A2V3IZY9 AdoMetDC-ODC fusion": "UPI000D9BD423", "A0A2V3IYX3 ODC-family": "UPI000D9E831A",
           "A0A2V3IKW4 DAPDC-like": "UPI000D81CFB8", "A0A2V3IW11 DAPDC-like": "UPI000D836759",
           "A0A2V3IZE8 agmatine iminohydrolase": "UPI000D819BF9"}


def main():
    f = next((S.ROOT / "data" / "p10").glob("uniparc_organism_id_448386*.json"))
    seqs = {e["uniParcId"]: e["sequence"]["value"] for e in json.loads(f.read_text(encoding="utf8"))}
    qs = {k: seqs[v] for k, v in QUERIES.items()}
    qsets = {}
    for k, q in qs.items():
        h, ok = S.kmer_hash(q)
        qsets[k] = np.unique(h[ok])
    best = {k: (0, None) for k in qs}
    for rec in SeqIO.parse(S.GEN / "GCA_003346895.1.fna", "fasta"):
        for frame, prot in S.translate(str(rec.seq)):
            h, ok = S.kmer_hash(prot)
            for k, qset in qsets.items():
                m = ok & np.isin(h, qset)
                if m.sum() < 5:
                    continue
                d = len(set(h[m].tolist()))
                if d > best[k][0]:
                    pos = np.nonzero(m)[0]
                    best[k] = (d, (rec.id, frame, int(pos[0]), int(pos[-1]), prot, len(rec.seq)))
    rows = []
    for k, (d, hit) in best.items():
        sid, frame, p0, p1, prot, ntlen = hit
        lo, hi = max(0, p0 - 400), min(len(prot), p1 + 400)
        score, ident, cols, qcov, tcov, _ = S.align(qs[k], prot[lo:hi])
        t_end = lo + tcov[1]                       # 0-based exclusive end in the frame protein
        after = prot[t_end:t_end + 30]
        stop = after.find("*")
        why = (f"stop codon {stop + 1} aa after the aligned end" if stop >= 0 else
               f"scaffold frame ends {len(prot) - t_end} aa after the aligned end" if len(prot) - t_end < 30 else
               "sequence continues without a stop (divergent or frameshifted)")
        row = {"query": k, "query_len": len(qs[k]), "scaffold": sid, "scaffold_nt": ntlen, "frame": frame,
               "distinct_query_5mers": d, "query_from": qcov[0], "query_to": qcov[1], "aligned_cols": cols,
               "identity_pct": round(100 * ident / cols, 1),
               "after_aligned_end": why if qcov[1] < len(qs[k]) else "query end reached"}
        rows.append(row)
        print(f"{k:38s} {sid} {frame} query {qcov[0]}-{qcov[1]}/{len(qs[k])} cols={cols} "
              f"id={row['identity_pct']}%  ({row['after_aligned_end']})", flush=True)
        if k.startswith("A0A2V3IZY9"):
            al = S.PairwiseAligner(mode="local", substitution_matrix=S.substitution_matrices.load("BLOSUM62"),
                                   open_gap_score=-11, extend_gap_score=-1).align(qs[k], prot[lo:hi])[0]
            mm = []
            for (qa, qb), (ta, tb) in zip(*al.aligned):
                for i in range(qb - qa):
                    if qs[k][qa + i] != prot[lo + ta + i]:
                        mm.append(f"{qs[k][qa + i]}{qa + i + 1}{prot[lo + ta + i]}")
            print(f"   fusion mismatches: {' '.join(mm) or 'none'}; protein after the hit: {after}", flush=True)
            row["mismatches"] = " ".join(mm)
    with open(S.RES / "p27_congener_control.tsv", "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]) if "mismatches" in rows[0] else list(rows[0]) + ["mismatches"],
                           delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(S.RES / "p27_congener_control.tsv")


if __name__ == "__main__":
    main()
