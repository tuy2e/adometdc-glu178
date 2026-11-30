"""p38 item C: are the codon alignments behind p18_dnds.tsv and p20_dnds_ci.tsv in frame?

The codon alignments are not stored on disk. p18 (main loop) and p20 (pair_codons) build them in memory the same way:
a FAMSA protein alignment of the pair (p18.align), then for each column with a residue in both sequences, the codons
cds[3*(p1-1):3*p1] and cds[3*(p2-1):3*p2] (p18_dnds.py main; p20_dnds_ci.py pair_codons - identical slicing).
CDS come from p18.cds_for (cached ENA records, data/p18_cds then data/p20_cds, via p20's cached()).

ON THIS MACHINE pyfamsa (FAMSA) and tmtools are blocked ("An Application Control policy has blocked this file").
Both are replaced by stubs that RAISE if called. p18.align (FAMSA) is therefore replaced by a SUBSTITUTE protein
aligner (Biopython global, BLOSUM62, gap 11/1, end gaps free). Consequence, stated in the report: the exact FAMSA
alignments used for the published numbers are NOT re-created; what is tested is (1) every CDS against its protein,
residue by residue (frame), and (2) p20.pair_codons' threading, unchanged, on a protein alignment of every pair.

Check per pair: build the full codon alignment over every column of the protein alignment (gap -> '---'),
translate it, and compare column by column with the protein alignment. Must be identical.
Per CDS: translate(cds) vs protein; on a mismatch, report the first bad residue and the frame offset (0/1/2) that
would restore the match from there.
POSITIVE CONTROL FIRST: the first pair with seq1's CDS shifted by one base (first base dropped, 'N' appended) must
be caught (mismatches > 0, offset reported). If it is not caught, no result is written.

Run:  py -3.12 p38c_codon_frame_check.py
Writes data/p38c/*, results/p38c_codon_frame_check.tsv (if the control passes)
"""
import csv
import json
import sys
import types
from pathlib import Path

for mod, fn in (("pyfamsa", ("Aligner", "Sequence")), ("tmtools", ("tm_align",))):
    try:
        __import__(mod)
    except ImportError:
        stub = types.ModuleType(mod)

        def _blocked(*a, _m=mod, **k):
            raise RuntimeError(f"{_m} is blocked on this machine")
        for f in fn:
            setattr(stub, f, _blocked)
        sys.modules[mod] = stub

from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Seq import Seq

import p18_dnds as p18
import p20_dnds_ci as p20

sys.stdout.reconfigure(encoding="utf8")
ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "p38c"
OUT.mkdir(parents=True, exist_ok=True)
_AL = PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                      open_gap_score=-11, extend_gap_score=-1, end_gap_score=0)


def substitute_align(s1, s2):
    a = _AL.align(s1, s2)[0]
    return a[0], a[1]


p18.align = substitute_align          # FAMSA blocked; see docstring


def tr(c):
    return "-" if c == "---" else str(Seq(c).translate()) if set(c) <= set("ACGT") else "X"


def frame_check(cds, prot):
    t = str(Seq(cds[:len(cds) // 3 * 3]).translate())
    n = min(len(t), len(prot))
    bad = next((i for i in range(n) if t[i] != prot[i] and prot[i] != "X"), None)
    if bad is None and len(t.rstrip("*")) == len(prot):
        return {"frame_ok": True}
    if bad is None:
        return {"frame_ok": False, "first_bad_residue": n + 1, "offset": "", "note": f"length {len(t)} vs {len(prot)}"}
    off = ""
    for k in (1, 2):
        s = cds[3 * bad + k:]
        tt = str(Seq(s[:len(s) // 3 * 3]).translate())
        # skipping k bases either restores the current residue (an inserted base) or the next one (a lost base)
        if tt[:10] == prot[bad:bad + 10] or tt[:10] == prot[bad + 1:bad + 11]:
            off = k
            break
    return {"frame_ok": False, "first_bad_residue": bad + 1, "offset": off}


def check_pair(sx, sy, cx, cy):
    cod, a1, a2 = p20.pair_codons(sx, sy, cx, cy)      # p20's threading, unchanged
    # (a) the codon pairs p20 actually uses: each codon must translate to its residue
    used_bad = [(p1, p2) for p1, p2, k1, k2 in cod if tr(k1) != sx[p1 - 1] or tr(k2) != sy[p2 - 1]]
    # (b) the full codon alignment over every column, translated, vs the protein alignment
    i = j = 0
    c1, c2 = [], []
    for x, y in zip(a1, a2):
        if x != "-":
            i += 1
        if y != "-":
            j += 1
        c1.append(cx[3 * (i - 1):3 * i] if x != "-" else "---")
        c2.append(cy[3 * (j - 1):3 * j] if y != "-" else "---")
    t1 = "".join(tr(c) if len(c) == 3 else "?" for c in c1)
    t2 = "".join(tr(c) if len(c) == 3 else "?" for c in c2)
    mism = [k for k in range(len(a1)) if (t1[k] != a1[k] and t1[k] != "X") or (t2[k] != a2[k] and t2[k] != "X")]
    return {"columns": len(a1), "codon_pairs_used": len(cod), "used_codon_mismatches": len(used_bad),
            "alignment_column_mismatches": len(mism), "first_bad_column": (mism[0] + 1) if mism else "",
            "identical": not mism and not used_bad}


def main():
    cand = p18.candidates()
    ents = json.loads(next((ROOT / "data" / "p10").glob("uniparc__feature_id_PF01536*.json")).read_text(encoding="utf8"))
    seq_of = {e["uniParcId"]: e["sequence"]["value"] for e in ents}
    pairs = []
    for r in csv.DictReader(open(ROOT / "results" / "p18_dnds.tsv", encoding="utf8"), delimiter="\t"):
        if r["cds1"] == "kept" and r["cds2"] == "kept":
            pairs.append(("p18_dnds.tsv", r["seq1"], r["seq2"]))
    for r in csv.DictReader(open(ROOT / "results" / "p20_dnds_ci.tsv", encoding="utf8"), delimiter="\t"):
        pairs.append(("p20_dnds_ci.tsv", r["seq1"], r["seq2"]))
    pairs = list(dict.fromkeys(pairs))
    seqs, cds, notes = {}, {}, {}
    for _, x, y in pairs:
        for a in (x, y):
            if a not in seqs:
                upi = cand[a]["upi"]
                seqs[a] = seq_of[upi]
                cds[a], notes[a] = p18.cds_for(upi, seqs[a])
    # positive control
    t0, x0, y0 = pairs[0]
    shifted = cds[x0][1:] + "N"
    pc = check_pair(seqs[x0], seqs[y0], shifted, cds[y0])
    fc = frame_check(shifted, seqs[x0])
    ok = (not pc["identical"]) and pc["alignment_column_mismatches"] > 0 and not fc["frame_ok"] and fc["offset"] == 2
    msg = (f"{'PASSED' if ok else 'FAILED'}: {x0} CDS shifted by +1 base -> pair check identical={pc['identical']}, "
           f"{pc['alignment_column_mismatches']} mismatching columns (first {pc['first_bad_column']}); frame check "
           f"first bad residue {fc.get('first_bad_residue')}, offset that restores the frame {fc.get('offset')} "
           f"(expected 2: dropping one base is undone by skipping two more)")
    unshifted = check_pair(seqs[x0], seqs[y0], cds[x0], cds[y0])
    msg += f"\n  same pair unshifted: identical={unshifted['identical']}"
    print(msg, flush=True)
    (OUT / "CONTROL_STATUS.txt").write_text(msg + "\n", encoding="utf8")
    if not ok:
        return
    crows = []
    for a in seqs:
        f = frame_check(cds[a], seqs[a]) if cds[a] else {"frame_ok": "", "note": "no CDS"}
        crows.append({"accession": a, "protein_len": len(seqs[a]), "cds_nt": len(cds[a] or ""),
                      "cds_source": notes[a], **f})
    rows = []
    for table, x, y in pairs:
        if not (cds[x] and cds[y]):
            rows.append({"table": table, "seq1": x, "seq2": y, "identical": "", "note": "a CDS was not recovered"})
            continue
        rows.append({"table": table, "seq1": x, "seq2": y, **check_pair(seqs[x], seqs[y], cds[x], cds[y])})
    for name, rs in (("p38c_cds_frame.tsv", crows), ("p38c_codon_frame_check.tsv", rows)):
        path = (ROOT / "results" / name) if name == "p38c_codon_frame_check.tsv" else OUT / name
        with open(path, "w", encoding="utf8", newline="") as fh:
            w = csv.DictWriter(fh, list(dict.fromkeys(k for r in rs for k in r)), delimiter="\t")
            w.writeheader()
            w.writerows(rs)
        print(path, flush=True)
    print(f"CDS checked {len(crows)}: frame ok {sum(r['frame_ok'] is True for r in crows)}; "
          f"pairs checked {len(rows)}: identical {sum(r['identical'] is True for r in rows)}, "
          f"not identical {sum(r['identical'] is False for r in rows)}, no CDS {sum(r['identical'] == '' for r in rows)}",
          flush=True)


if __name__ == "__main__":
    main()
