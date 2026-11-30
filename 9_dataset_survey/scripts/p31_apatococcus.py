"""p31 item 6: are the two Apatococcus fuscideae fusions (A0AAW1T1C3 = WJX84_010671, A0AAW1STH3 = WJX84_010316) a
duplicated real gene (shared flanks / synteny) or two independent merges?

Inputs (NCBI efetch gbwithparts, saved as-is): data/p31_apatococcus/JALJOV010000515.1.gb (T1C3, + strand) and
JALJOV010001043.1.gb (STH3, - strand, partial: CDS complement(<806..4883), so its 3' end runs off the contig start).

Everything is put in gene orientation (5'->3' of the fusion). Comparisons, each scored against a shuffled background
(N_SHUF shuffles of the second sequence, same composition; z = (score - mean) / sd; 'similar' needs z >= 8 AND the
score above every shuffle):
  1. POSITIVE CONTROL: the two fusion proteins (SW, BLOSUM62 11/1), whole and by part (AdoMetDC / linker / PLP,
     p7 boundaries). Must be 'similar' for the whole protein, otherwise the method cannot see paralogy and the
     flank results are not reported.
  2. Neighbouring genes: every flanking protein of one locus against every flanking protein of the other (SW).
  3. Genomic flanks, nucleotide local alignment (match 2 / mismatch -3 / gap -5,-2, blastn-like): 5' flank
     (FLANK nt upstream of the start codon) T1C3 vs STH3; 3' flank (FLANK nt downstream of the stop) - STH3 has
     none, reported as missing.
  4. Gene body, nucleotide: linker-region introns of T1C3 vs STH3 (sequence, not just length).
Run:  py -3.12 p31_apatococcus.py
Writes data/p31_apatococcus/p31_apatococcus_comparisons.tsv (only if the control passes) and CONTROL_STATUS.txt
"""
import csv
import random
import statistics as st
import sys

from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

import p27_genome_scan as S

sys.stdout.reconfigure(encoding="utf8")
D = S.ROOT / "data" / "p31_apatococcus"
N_SHUF, FLANK, ZMIN = 50, 5000, 8.0
P7 = {"T1C3": (310, 352), "STH3": (223, 294)}      # adometdc_end, plp_start (results/p7_linkers.tsv)


def prot_al():
    return PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                           open_gap_score=-11, extend_gap_score=-1)


def nt_al():
    a = PairwiseAligner(mode="local", match_score=2, mismatch_score=-3)
    a.open_gap_score, a.extend_gap_score = -5, -2
    return a


def score_vs_background(al, a, b, seed=1):
    if not a or not b:
        return None
    aln = al.align(a, b)[0]
    s = aln.score
    rng = random.Random(seed)
    bg = []
    for _ in range(N_SHUF):
        x = list(b)
        rng.shuffle(x)
        bg.append(al.score(a, "".join(x)))
    m, sd = st.mean(bg), st.pstdev(bg) or 1.0
    ident = sum(1 for (s0, s1), (t0, t1) in zip(*aln.aligned) for i in range(s1 - s0) if a[s0 + i] == b[t0 + i])
    cols = sum(s1 - s0 for s0, s1 in aln.aligned[0])
    z = (s - m) / sd
    return {"score": s, "bg_mean": round(m, 1), "bg_max": max(bg), "z": round(z, 1),
            "identity_pct": round(100 * ident / cols, 1) if cols else "", "aligned_cols": cols,
            "a_span": f"{aln.aligned[0][0][0] + 1}-{aln.aligned[0][-1][1]}" if cols else "",
            "b_span": f"{aln.aligned[1][0][0] + 1}-{aln.aligned[1][-1][1]}" if cols else "",
            "similar": z >= ZMIN and s > max(bg)}


def locus(gbfile, tag):
    rec = SeqIO.read(gbfile, "genbank")
    cdss = [f for f in rec.features if f.type == "CDS"]
    target = next(f for f in cdss if f.qualifiers["locus_tag"][0] == tag)
    strand = target.location.strand
    seq = rec.seq if strand == 1 else rec.seq.reverse_complement()
    L = len(rec.seq)

    def conv(x):              # contig coordinate (0-based) -> gene-orientation coordinate
        return x if strand == 1 else L - 1 - x

    parts = sorted(target.location.parts, key=lambda p: int(p.start), reverse=(strand == -1))
    exons = [tuple(sorted((conv(int(p.start)), conv(int(p.end) - 1)))) for p in parts]
    start, end = exons[0][0], exons[-1][1]
    introns = [(exons[i][1] + 1, exons[i + 1][0] - 1) for i in range(len(exons) - 1)]
    # protein residue after which each intron falls
    cum, ipos = 0, []
    for i, (a, b) in enumerate(exons[:-1]):
        cum += b - a + 1
        ipos.append(round(cum / 3, 1))
    neigh = []
    for f in cdss:
        if f is target:
            continue
        mid = conv((int(f.location.start) + int(f.location.end)) // 2)
        side = "5prime" if mid < start else "3prime"
        same = f.location.strand == strand
        neigh.append({"tag": f.qualifiers["locus_tag"][0], "pid": f.qualifiers.get("protein_id", ["?"])[0],
                      "prot": f.qualifiers.get("translation", [""])[0], "side": side, "same_strand": same,
                      "dist": (start - conv(int(f.location.end) - 1) if side == "5prime" else
                               conv(int(f.location.start)) - end) if strand == 1 else
                              (start - min(conv(int(f.location.start)), conv(int(f.location.end) - 1)) if side == "5prime"
                               else min(conv(int(f.location.start)), conv(int(f.location.end) - 1)) - end)})
    return {"id": rec.id, "len": L, "strand": strand, "seq": str(seq), "start": start, "end": end, "exons": exons,
            "introns": introns, "intron_after_residue": ipos, "prot": target.qualifiers["translation"][0],
            "partial": "<" in str(target.location) or ">" in str(target.location), "neigh": neigh,
            "flank5": str(seq[max(0, start - FLANK):start]), "flank3": str(seq[end + 1:end + 1 + FLANK])}


def main():
    T = locus(D / "JALJOV010000515.1.gb", "WJX84_010671")
    H = locus(D / "JALJOV010001043.1.gb", "WJX84_010316")
    for n, x in (("T1C3", T), ("STH3", H)):
        print(f"{n}: {x['id']} strand {x['strand']} gene {x['start'] + 1}-{x['end'] + 1} (gene orientation), "
              f"{len(x['exons'])} exons, partial={x['partial']}, protein {len(x['prot'])} aa; introns "
              f"{[b - a + 1 for a, b in x['introns']]} nt after residues {x['intron_after_residue']}; "
              f"5' flank {len(x['flank5'])} nt, 3' flank {len(x['flank3'])} nt", flush=True)
        for g in x["neigh"]:
            print(f"   neighbour {g['tag']} {g['pid']} {g['side']} same_strand={g['same_strand']} "
                  f"gap {g['dist']} nt, {len(g['prot'])} aa", flush=True)
    rows = []

    def add(kind, a_name, b_name, res):
        if res is None:
            rows.append({"comparison": kind, "a": a_name, "b": b_name, "result": "not possible (sequence missing)"})
            print(f"{kind}: {a_name} vs {b_name}: not possible", flush=True)
            return None
        rows.append({"comparison": kind, "a": a_name, "b": b_name, **res})
        print(f"{kind}: {a_name} vs {b_name}: score {res['score']:.0f} (shuffled mean {res['bg_mean']}, max "
              f"{res['bg_max']:.0f}, z {res['z']}) id {res['identity_pct']} % over {res['aligned_cols']} cols "
              f"[{res['a_span']} / {res['b_span']}] -> {'SIMILAR' if res['similar'] else 'not similar'}", flush=True)
        return res

    pa = prot_al()
    c = add("CONTROL protein", "T1C3", "STH3", score_vs_background(pa, T["prot"], H["prot"]))
    ok = bool(c and c["similar"])
    (D / "CONTROL_STATUS.txt").write_text(f"{'PASSED' if ok else 'FAILED'}: fusion proteins T1C3 vs STH3 "
                                          f"z {c and c['z']} identity {c and c['identity_pct']} %\n", encoding="utf8")
    if not ok:
        print("CONTROL FAILED - flank comparisons not reported", flush=True)
        return
    for part, f in (("AdoMetDC", lambda p, k: p[:P7[k][0]]), ("linker", lambda p, k: p[P7[k][0]:P7[k][1] - 1]),
                    ("PLP", lambda p, k: p[P7[k][1] - 1:])):
        add(f"protein part {part}", "T1C3", "STH3", score_vs_background(pa, f(T["prot"], "T1C3"), f(H["prot"], "STH3")))
    for g in T["neigh"]:
        for h in H["neigh"]:
            add(f"neighbour protein ({g['side']} vs {h['side']})", f"{g['tag']} {g['pid']}", f"{h['tag']} {h['pid']}",
                score_vs_background(pa, g["prot"], h["prot"]) if g["prot"] and h["prot"] else None)
    na = nt_al()
    add("genomic 5' flank (nt)", f"T1C3 {len(T['flank5'])} nt", f"STH3 {len(H['flank5'])} nt",
        score_vs_background(na, T["flank5"], H["flank5"]))
    add("genomic 3' flank (nt)", f"T1C3 {len(T['flank3'])} nt", f"STH3 {len(H['flank3'])} nt",
        score_vs_background(na, T["flank3"], H["flank3"]) if H["flank3"] and T["flank3"] else None)
    # introns falling in the linker (protein residue between AdoMetDC end - 30 and PLP start + 30)
    for n, x, k in (("T1C3", T, "T1C3"), ("STH3", H, "STH3")):
        x["linker_introns"] = [(x["introns"][i], r) for i, r in enumerate(x["intron_after_residue"])
                               if P7[k][0] - 30 <= r <= P7[k][1] + 30]
        print(f"{n} junction-region introns: {[(b - a + 1, r) for (a, b), r in x['linker_introns']]}", flush=True)
    for i, ((ta, tb), tr) in enumerate(T["linker_introns"]):
        for j, ((ha, hb), hr) in enumerate(H["linker_introns"]):
            add("junction intron sequence (nt)", f"T1C3 intron after res {tr} ({tb - ta + 1} nt)",
                f"STH3 intron after res {hr} ({hb - ha + 1} nt)",
                score_vs_background(na, T["seq"][ta:tb + 1], H["seq"][ha:hb + 1]))
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(D / "p31_apatococcus_comparisons.tsv", "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(D / "p31_apatococcus_comparisons.tsv", flush=True)


if __name__ == "__main__":
    main()
