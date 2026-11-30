#!/usr/bin/env python3
"""p36: Smith-Waterman of candidate standalone decarboxylases vs human ODC P11926.
Same method as p17/p33: local alignment, BLOSUM62, gap open 11, extend 1.
Reads the residue aligned to each of the 13 human ODC functional positions.
"""
import sys
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices

REF = "/mnt/user-data/uploads/adometdc-glu178/9_dataset_survey/data/references/decarboxylases.fasta"
CAND = sys.argv[1] if len(sys.argv) > 1 else "candidates.fasta"

SITES = [69, 197, 200, 237, 274, 275, 276, 277, 331, 332, 360, 361, 389]
LABEL = {69: "K69", 197: "H197", 200: "S200", 237: "G237", 274: "E274",
         275: "P275", 276: "G276", 277: "R277", 331: "Y331", 332: "D332",
         360: "C360", 361: "D361", 389: "Y389"}

refs = {r.id.split("|")[1]: str(r.seq) for r in SeqIO.parse(REF, "fasta")}
human = refs["P11926"]
ecoli = refs["P00861"]           # DAPDC outgroup, for family discrimination
assert len(human) == 461, len(human)
# sanity: the 13 residues must be what we claim they are
expect = "KHSGEPGRYDCDY"
got = "".join(human[p - 1] for p in SITES)
assert got == expect, f"reference site check FAILED: {got} != {expect}"
print(f"reference P11926 site check OK: {got}\n")

al = Align.PairwiseAligner()
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -11
al.extend_gap_score = -1
al.mode = "local"


def score_vs(seq, ref):
    a = al.align(ref, seq)[0]
    ident = sum(1 for x, y in zip(a[0], a[1]) if x == y and x != "-")
    aln_len = len(a[0])
    return a, a.score, 100.0 * ident / aln_len


def read_sites(aln, qseq):
    """Map each 1-based human ODC position to the aligned candidate residue.

    Uses aln.aligned (ungapped block coordinates in the FULL sequences), so
    the local-alignment offset is handled correctly. A reference position
    inside the alignment span but not in any block is aligned to a gap ('-');
    a position outside the span is '.' (not covered).
    """
    tblocks, qblocks = aln.aligned
    m = {}
    for (ts, te), (qs, qe) in zip(tblocks, qblocks):
        assert te - ts == qe - qs
        for off in range(te - ts):
            m[ts + off + 1] = qseq[qs + off]      # 1-based ref pos
    span_lo = tblocks[0][0] + 1
    span_hi = tblocks[-1][1]
    out = {}
    for p in SITES:
        if p in m:
            out[p] = m[p]
        elif span_lo <= p <= span_hi:
            out[p] = "-"
        else:
            out[p] = "."
    return out


rows = []
for rec in SeqIO.parse(CAND, "fasta"):
    acc = rec.id
    sp = rec.description.split()[1]
    s = str(rec.seq)
    aH, scH, idH = score_vs(s, human)
    _, scE, idE = score_vs(s, ecoli)
    sites = read_sites(aH, s)
    fam = "ODC" if idH >= 35 and idH > idE else ("DAPDC" if idE >= idH else "?")
    rows.append((sp, acc, len(s), scH, idH, scE, idE, fam, sites))

hdr = ["species", "uniparc", "len", "SW_vs_ODC", "%id_ODC", "SW_vs_DAPDC",
       "%id_DAPDC", "family"] + [LABEL[p] for p in SITES]
print("\t".join(hdr))
for sp, acc, L, scH, idH, scE, idE, fam, sites in rows:
    cells = [sp, acc, str(L), f"{scH:.0f}", f"{idH:.1f}", f"{scE:.0f}",
             f"{idE:.1f}", fam] + [sites[p] for p in SITES]
    print("\t".join(cells))

print("\n--- ODC-family calls only, K69 / C360 ---")
for sp, acc, L, scH, idH, scE, idE, fam, sites in rows:
    if fam != "ODC":
        continue
    k69 = sites[69]
    c360 = sites[360]
    verdict = []
    verdict.append("K69 KEPT" if k69 == "K" else f"K69 LOST (->{k69})")
    verdict.append("C360 KEPT" if c360 == "C" else f"C360 LOST (->{c360})")
    print(f"{sp:28s} {acc}  {idH:.1f}%  " + " | ".join(verdict))
