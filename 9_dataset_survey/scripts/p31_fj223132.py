"""p31 item 3: GenBank FJ223132 (Grateloupia imbricata ODC, Garcia-Jimenez 2009) - standalone or fused?

Reads data/p31_blast/FJ223132.gb (NCBI efetch, saved as-is) and checks:
  - CDS length, exon structure, translation (our translation of the CDS join vs the /translation qualifier)
  - what lies upstream of the start codon in the clone (in-frame stop? how much sequence?)
  - Pfam domains by EBI hmmscan, for FJ223132 and for the positive control A0A2V3IZY9 (the G. chorda fusion,
    which must show PF01536 AdoMetDC + PF02784/PF00278 ODC; if it does not, the domain check is not trusted)
  - Smith-Waterman identity to human ODC P11926 and to the fusion's ODC half, and where the alignment starts
    on human ODC (how much N-terminus the clone lacks)

Run:  py -3.12 p31_fj223132.py
"""
import sys

from Bio import SeqIO

import p28_loci as P

sys.stdout.reconfigure(encoding="utf8")
OUT = P.ROOT / "data" / "p31_blast"
OUT.mkdir(parents=True, exist_ok=True)
P.DATA = OUT        # hmmscan() caches its FASTA/TSV in P.DATA


def sw(a, b):
    aln = P.aligner().align(a, b)[0]
    ident = sum(1 for (s0, s1), (t0, t1) in zip(*aln.aligned) for i in range(s1 - s0) if a[s0 + i] == b[t0 + i])
    alen = aln.aligned[0][-1][1] - aln.aligned[0][0][0]
    return dict(score=aln.score, ident=round(100 * ident / alen, 1), q=(aln.aligned[0][0][0] + 1, aln.aligned[0][-1][1]),
                t=(aln.aligned[1][0][0] + 1, aln.aligned[1][-1][1]))


def main():
    rec = SeqIO.read(OUT / "FJ223132.gb", "genbank")
    cds = next(f for f in rec.features if f.type == "CDS")
    gene = next(f for f in rec.features if f.type == "gene")
    mrna = next(f for f in rec.features if f.type == "mRNA")
    given = cds.qualifiers["translation"][0]
    nt = cds.location.extract(rec.seq)
    ours = str(nt.translate())
    print("record:", rec.id, len(rec), "bp", rec.annotations["molecule_type"], "|", rec.description)
    print("organism:", rec.annotations["organism"], "| taxonomy:", "; ".join(rec.annotations["taxonomy"]))
    print("gene:", gene.location, "| mRNA:", mrna.location, "| CDS:", cds.location)
    print("CDS nt:", len(nt), "| exons:", [(int(p.start) + 1, int(p.end)) for p in cds.location.parts])
    print("translation qualifier:", len(given), "aa | our translation:", len(ours.rstrip("*")), "aa, ends with stop:",
          ours.endswith("*"), "| identical:", ours.rstrip("*") == given)

    start = int(cds.location.parts[0].start)          # 0-based first nt of ATG
    up = rec.seq[start % 3:start]
    up_aa = str(up.translate())
    print(f"upstream of ATG: {start} nt in the clone; in-frame translation: {up_aa}  (stops: {up_aa.count('*')})")
    stop_end = int(cds.location.parts[-1].end)
    print(f"downstream of stop: {len(rec) - stop_end} nt")

    q = P.queries()
    fusion, hodc = q["A0A2V3IZY9"], q["P11926"]
    for name, seq in [("FJ223132_ACO40487", given), ("control_A0A2V3IZY9", fusion)]:
        print(f"hmmscan {name} ({len(seq)} aa): {P.hmmscan(name, seq)}")
    for name, ref in [("human ODC P11926", hodc), ("A0A2V3IZY9 fusion", fusion)]:
        r = sw(given, ref)
        print(f"SW FJ223132 vs {name}: {r['ident']} % identity, FJ {r['q'][0]}-{r['q'][1]} on {name} "
              f"{r['t'][0]}-{r['t'][1]} (ref length {len(ref)}), score {r['score']:.0f}")
    aln = P.aligner().align(given, hodc)[0]
    for pos in (69, 360):                            # human ODC catalytic Lys (PLP Schiff base) and Cys
        hit = [(s0 + pos - 1 - t0) for (s0, s1), (t0, t1) in zip(*aln.aligned) if t0 <= pos - 1 < t1]
        print(f"human ODC {hodc[pos - 1]}{pos} aligns to FJ223132 " +
              (f"{given[hit[0]]}{hit[0] + 1}" if hit else "nothing (gap / outside alignment)"))
    print("human ODC 1-60:", hodc[:60])
    print("FJ223132 1-40: ", given[:40])
    print("FJ223132 last 40:", given[-40:], "| human ODC last 60:", hodc[-60:])


if __name__ == "__main__":
    main()
