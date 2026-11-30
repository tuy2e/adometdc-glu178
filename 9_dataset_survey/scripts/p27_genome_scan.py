"""p27 part 3: look for the AdoMetDC-ODC fusion in an UNANNOTATED genome assembly by a translated scan.

No BLAST/DIAMOND is installed, so this is a small tblastn substitute:
  1. download the assembly FASTA from the NCBI Datasets API (cached in data/p27/genomes/);
  2. translate every scaffold in 6 frames (numpy codon table, standard code);
  3. seed: exact 5-mer matches to the query protein (A0A2V3IZY9, the G. chorda fusion);
  4. group seeds per scaffold/frame into windows (seeds within 1,500 aa of each other) and rank by the number of
     distinct query 5-mers matched (raw seed counts are inflated by repeats); the top 15 are aligned;
  5. for the top windows, Smith-Waterman (Biopython PairwiseAligner, BLOSUM62, gap open 11 / extend 1) of the query
     against the translated window; identity = identical / aligned columns (gaps excluded), reported for the whole
     alignment and for the AdoMetDC (query 26-318), linker (319-392) and ODC (393-730) parts (Pfam spans of
     A0A2V3IZY9 in p10_fusion_search.tsv).
A gene with introns gives one alignment per exon; stop codons (*) inside a window stop a local alignment.
The G. chorda genome (GCA_003194525.1) is scanned as a positive control (expected: 100 % over the whole query,
the gene is single-exon, p23).

Run:  py -3.12 p27_genome_scan.py GCA_003346895.1 GCA_003194525.1
Writes results/p27_genome_scan.tsv (one row per reported window).
"""
import csv
import io
import json
import sys
import time
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices  # noqa: re-used by p27_congener_control

sys.stdout.reconfigure(encoding="utf8")
ROOT = Path(__file__).resolve().parent.parent
DATA, RES = ROOT / "data" / "p27", ROOT / "results"
GEN = DATA / "genomes"
GEN.mkdir(parents=True, exist_ok=True)
UA = {"User-Agent": "adometdc-dataset-survey/1.0"}
K = 5
TOP = 15
PARTS = {"AdoMetDC": (26, 318), "linker": (319, 392), "ODC": (393, 730)}

AA = "ACDEFGHIKLMNPQRSTVWY"
CODE = {}
bases = "TCAG"
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
k = 0
for a in bases:
    for b in bases:
        for c in bases:
            CODE[a + b + c] = aas[k]
            k += 1
NT = np.full(256, 4, dtype=np.uint8)
for i, ch in enumerate("TCAG"):
    NT[ord(ch)] = i
    NT[ord(ch.lower())] = i
TABLE = np.frombuffer(aas.encode(), dtype=np.uint8)
AAIDX = np.full(256, 20, dtype=np.int64)
for i, ch in enumerate(AA):
    AAIDX[ord(ch)] = i


def query_seq():
    f = next((ROOT / "data" / "p10").glob("uniparc_organism_id_448386*.json"))
    for e in json.loads(f.read_text(encoding="utf8")):
        if e["uniParcId"] == "UPI000D9BD423":     # = A0A2V3IZY9
            return e["sequence"]["value"]
    raise SystemExit("query not found")


def genome(acc):
    fa = GEN / f"{acc}.fna"
    if fa.exists():
        return fa
    url = (f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download"
           "?include_annotation_type=GENOME_FASTA")
    print(f"downloading {acc} ...", flush=True)
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=600) as r:
        z = zipfile.ZipFile(io.BytesIO(r.read()))
    name = next(n for n in z.namelist() if n.endswith((".fna", ".fa", ".fasta")))
    fa.write_bytes(z.read(name))
    print(f"  saved {fa} ({fa.stat().st_size / 1e6:.1f} MB)", flush=True)
    return fa


def translate(nt):
    """6 frames of a nucleotide string -> list of (frame label, protein string)."""
    s = np.frombuffer(nt.encode(), dtype=np.uint8)
    idx = NT[s]
    # complement in the T=0 C=1 A=2 G=3 coding is T<->A, C<->G; 4 (N etc.) stays 4
    rc = np.array([2, 3, 0, 1, 4], dtype=np.uint8)[idx[::-1]]
    out = []
    for strand, arr in (("+", idx), ("-", rc)):
        for f in range(3):
            a = arr[f:]
            n = len(a) // 3
            if n == 0:
                out.append((f"{strand}{f + 1}", ""))
                continue
            c = a[:3 * n].reshape(n, 3).astype(np.int64)
            bad = (c == 4).any(1)
            code = c[:, 0] * 16 + c[:, 1] * 4 + c[:, 2]
            code[bad] = 0
            p = TABLE[code].copy()
            p[bad] = ord("X")
            out.append((f"{strand}{f + 1}", p.tobytes().decode()))
    return out


def kmer_hash(prot):
    a = AAIDX[np.frombuffer(prot.encode(), dtype=np.uint8)]
    if len(a) < K:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=bool)
    h = np.zeros(len(a) - K + 1, dtype=np.int64)
    ok = np.ones(len(a) - K + 1, dtype=bool)
    for j in range(K):
        col = a[j:len(a) - K + 1 + j]
        h = h * 21 + col
        ok &= col < 20
    return h, ok


def scan(acc, q):
    qh, qok = kmer_hash(q)
    qset = np.unique(qh[qok])
    windows = []
    t0 = time.time()
    n = 0
    for rec in SeqIO.parse(genome(acc), "fasta"):
        n += 1
        for frame, prot in translate(str(rec.seq)):
            h, ok = kmer_hash(prot)
            pos = np.nonzero(ok & np.isin(h, qset))[0]
            if len(pos) < 3:
                continue
            # rank a window by the number of DISTINCT query 5-mers it matches (repeats inflate raw seed counts)
            def emit(g):
                windows.append((len(set(h[g].tolist())), rec.id, frame, int(g[0]), int(g[-1]), prot))
            group = [pos[0]]
            for p in pos[1:]:
                if p - group[-1] > 1500:
                    emit(group)
                    group = [p]
                else:
                    group.append(p)
            emit(group)
        if n % 2000 == 0:
            print(f"  {acc}: {n} sequences scanned, {time.time() - t0:.0f} s", flush=True)
    print(f"  {acc}: {n} sequences, {time.time() - t0:.0f} s", flush=True)
    windows.sort(key=lambda w: -w[0])
    return windows


def align(q, target):
    al = PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                         open_gap_score=-11, extend_gap_score=-1)
    a = al.align(q, target)[0]
    ident, cols = 0, 0
    part = {k: [0, 0] for k in PARTS}
    for (qs, qe), (ts, te) in zip(*a.aligned):
        for i in range(qe - qs):
            qa, ta = q[qs + i], target[ts + i]
            cols += 1
            ident += qa == ta
            for k, (s, e) in PARTS.items():
                if s <= qs + i + 1 <= e:
                    part[k][0] += qa == ta
                    part[k][1] += 1
    qcov = (a.aligned[0][0][0] + 1, a.aligned[0][-1][1])
    tcov = (a.aligned[1][0][0], a.aligned[1][-1][1])
    return a.score, ident, cols, qcov, tcov, part


def main():
    q = query_seq()
    rows = []
    for acc in sys.argv[1:]:
        ws = scan(acc, q)
        for rank, (nseed, sid, frame, p0, p1, prot) in enumerate(ws[:TOP], 1):
            lo, hi = max(0, p0 - 400), min(len(prot), p1 + 400)
            score, ident, cols, qcov, tcov, part = align(q, prot[lo:hi])
            row = {"assembly": acc, "rank": rank, "scaffold": sid, "frame": frame, "distinct_query_5mers": nseed,
                   "query_from": qcov[0], "query_to": qcov[1], "aligned_cols": cols,
                   "identity_pct": round(100 * ident / cols, 1) if cols else "",
                   "frame_aa_from": lo + tcov[0] + 1, "frame_aa_to": lo + tcov[1], "sw_score": score}
            for kname, (i_, c_) in part.items():
                row[f"{kname}_identity_pct"] = round(100 * i_ / c_, 1) if c_ else ""
                row[f"{kname}_cols"] = c_
            rows.append(row)
            print(f"  #{rank} {sid} {frame} seeds={nseed} query {qcov[0]}-{qcov[1]} cols={cols} "
                  f"id={row['identity_pct']}%  AdoMetDC {row['AdoMetDC_identity_pct']} / linker "
                  f"{row['linker_identity_pct']} / ODC {row['ODC_identity_pct']}", flush=True)
    with open(RES / "p27_genome_scan.tsv", "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(RES / "p27_genome_scan.tsv")


if __name__ == "__main__":
    main()
