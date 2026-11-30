"""p28 follow-up: add composition evidence to results/p28_loci.tsv (no new search).

For each locus, the genomic side of its best-scoring significant hit (results/p28_hits.tsv) is re-translated from
NBIV01 and three columns are added:
  target_GAVR_pct   % Gly+Ala+Val+Arg in the translated genomic segment (GC-rich DNA read in any frame is rich
                    in these, because GGN, GCN, GTN and CGN code G, A, V and R; the ODC-family proteins assigned
                    here have 28-36 %)
  target_stops      in-frame stop codons inside the aligned genomic segment (a real exon has none)
  n_queries_hitting how many of the 7 queries hit the locus at E <= 1e-5
and a 'verdict' column:
  'named gene'                     assigned by a >= 98 % self-hit (p28_loci.py)
  'low-complexity artifact'        unassigned AND hit by one query only AND GAVR >= 50 % or a stop codon inside
  'UNASSIGNED - needs checking'    anything else

Run:  py -3.12 p28_annotate.py
"""
import csv
import sys

from Bio import SeqIO

import p27_genome_scan as S
import p28_loci as P

sys.stdout.reconfigure(encoding="utf8")


def main():
    hits = [h for h in csv.DictReader(open(P.RES / "p28_hits.tsv", encoding="utf8"), delimiter="\t")
            if h["confidence"] == "significant"]
    loci = list(csv.DictReader(open(P.RES / "p28_loci.tsv", encoding="utf8"), delimiter="\t"))
    contigs = {l["contig"] for l in loci}
    G = {r.id: str(r.seq) for r in SeqIO.parse(P.GENOME, "fasta") if r.id in contigs}
    for l in loci:
        if l["locus"] == "manual-only":
            continue
        a, b = int(l["nt_start"]), int(l["nt_end"])
        hs = [h for h in hits if h["contig"] == l["contig"] and int(h["nt_start"]) <= b and int(h["nt_end"]) >= a]
        best = max(hs, key=lambda h: float(h["sw_score"]))
        prot = dict(S.translate(G[l["contig"]]))[best["frame"]]
        t = prot[int(best["frame_aa_start"]) - 1:int(best["frame_aa_end"])]
        gavr = 100 * sum(t.count(c) for c in "GAVR") / len(t)
        l["target_GAVR_pct"] = round(gavr, 1)
        l["target_stops"] = t.count("*")
        l["n_queries_hitting"] = len({h["query"] for h in hs})
        if l["assigned_protein"] != "UNASSIGNED":
            l["verdict"] = "named gene"
        elif l["n_queries_hitting"] == 1 and (gavr >= 50 or t.count("*")):
            l["verdict"] = "low-complexity artifact"
        else:
            l["verdict"] = "UNASSIGNED - needs checking"
        print(f"{l['locus']:4s} {l['contig']} {a}-{b} {l['assigned_protein'][:40]:40s} GAVR {gavr:5.1f} "
              f"stops {t.count('*')} queries {l['n_queries_hitting']} -> {l['verdict']}", flush=True)
    keys = list(dict.fromkeys(k for l in loci for k in l))
    with open(P.RES / "p28_loci.tsv", "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t")
        w.writeheader()
        w.writerows(loci)
    print(P.RES / "p28_loci.tsv")

    # every hit (significant and weak): which locus it falls in, and the same composition evidence
    allh = list(csv.DictReader(open(P.RES / "p28_hits.tsv", encoding="utf8"), delimiter="\t"))
    G = {r.id: str(r.seq) for r in SeqIO.parse(P.GENOME, "fasta") if r.id in {h["contig"] for h in allh}}
    tr = {}
    for h in allh:
        if h["contig"] not in tr:
            tr[h["contig"]] = dict(S.translate(G[h["contig"]]))
        t = tr[h["contig"]][h["frame"]][int(h["frame_aa_start"]) - 1:int(h["frame_aa_end"])]
        gavr = 100 * sum(t.count(c) for c in "GAVR") / len(t)
        h["target_GAVR_pct"] = round(gavr, 1)
        h["target_stops"] = t.count("*")
        a, b = int(h["nt_start"]), int(h["nt_end"])
        L = next((l for l in loci if l["locus"] != "manual-only" and l["contig"] == h["contig"]
                  and int(l["nt_start"]) <= b and int(l["nt_end"]) >= a), None)
        h["locus"] = L["locus"] if L else "-"
        if L:
            h["assignment"] = L["assigned_protein"] if L["verdict"] == "named gene" else L["verdict"]
        elif gavr >= 50 or t.count("*"):
            h["assignment"] = "low-complexity artifact (weak hit, no locus)"
        else:
            h["assignment"] = "UNASSIGNED weak hit - needs checking"
    keys = list(dict.fromkeys(k for h in allh for k in h))
    with open(P.RES / "p28_hits.tsv", "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t")
        w.writeheader()
        w.writerows(allh)
    from collections import Counter
    for k, v in Counter((h["confidence"], h["assignment"]) for h in allh).most_common():
        print(v, k)
    for h in allh:
        if h["assignment"].startswith("UNASSIGNED"):
            print("  check:", h["query"], h["contig"], h["frame"], h["nt_start"], h["nt_end"], "q", h["query_from"],
                  h["query_to"], h["identity_pct"], "% E", h["evalue"], "GAVR", h["target_GAVR_pct"])
    print(P.RES / "p28_hits.tsv")


if __name__ == "__main__":
    main()
