"""p28: map every decarboxylase-related locus in the Gracilariopsis chorda genome (NBIV01, GCA_003194525.1).

Reuses the six-frame translation of scripts/p27_genome_scan.py (minus-strand bug fixed there in p27).

1. HITS. Seven queries: the five G. chorda proteins (A0A2V3IZY9 fusion, A0A2V3IYX3, A0A2V3IKW4, A0A2V3IW11,
   A0A2V3IZE8; sequences from the p10 UniParc cache), human ODC P11926 (data/references/decarboxylases.fasta) and
   the Gracilaria gracilis ADC (data/p27/adc_query_Gracilaria_gracilis_UPI00403B44F3.fasta).
   Seeding is BLAST-like and more sensitive than p27's: exact 4-mer matches, kept only when two fall on the same
   diagonal within 40 aa ("two-hit"); two-hit seeds within 800 aa of each other form one candidate window
   (padded 400 aa each side). Each window is aligned with Smith-Waterman (BLOSUM62, gap 11/1). Confidence is a
   BLAST-style E-value (Karlin-Altschul; BLOSUM62 gap 11/1 lambda 0.267, K 0.041; search space = query length x
   total translated genome length, no edge correction): E <= 1e-5 'significant', 1e-5 < E <= 0.01 'weak';
   E > 0.01 not reported. Coordinates are converted from frame amino acids to contig nucleotides (1-based,
   forward strand, start < end).
2. LOCI. Significant hits from all queries are merged into loci (same contig and strand, overlapping or within
   300 nt). A locus is assigned to a G. chorda protein when that protein's own query aligns there at >= 98 %
   identity; 'partial' if >= 98 % over < 90 % of the protein (gene split by introns or contig end); otherwise
   'UNASSIGNED'. The user's three manual BLAST runs are matched to loci by overlap.
3. CHARACTERISE. For every unassigned locus, and for the two coordinates asked about (NBIV01000020.1
   ~93,405-93,704 and NBIV01000040.1 ~46,888-47,757), the translated region (the best hit's frame, extended to
   the nearest stop codons) is (a) aligned to every decarboxylase reference (data/references/decarboxylases.fasta
   plus the p10 extra references O50657, A0A8F1NN86, Q949X7 from data/p10/extra_refs.json); (b) searched
   against Pfam 37 with EBI's HMMER web service (hmmscan; no identifier sent; raw TSV kept in data/p28/);
   (c) aligned to human ODC to read the residues at K69 (PLP Schiff-base lysine) and C360 (catalytic cysteine).

Run:  py -3.12 p28_loci.py          (about 10 min; progress printed)
Writes results/p28_hits.tsv, results/p28_loci.tsv, results/p28_characterise.tsv, data/p28/*
"""
import csv
import json
import re
import sys
import time
import urllib.request
from collections import defaultdict
from pathlib import Path

import numpy as np
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

import p27_genome_scan as S

sys.stdout.reconfigure(encoding="utf8")
ROOT = S.ROOT
RES, DATA = ROOT / "results", ROOT / "data" / "p28"
DATA.mkdir(parents=True, exist_ok=True)
GENOME = S.GEN / "GCA_003194525.1.fna"
K, DIAG_WIN, CLUSTER_GAP, PAD = 4, 40, 800, 400
LAMBDA, KAPPA = 0.267, 0.041
E_SIG, E_WEAK = 1e-5, 1e-2
UA = {"User-Agent": "adometdc-dataset-survey/1.0"}
GC = {"A0A2V3IZY9": "UPI000D9BD423", "A0A2V3IYX3": "UPI000D9E831A", "A0A2V3IKW4": "UPI000D81CFB8",
      "A0A2V3IW11": "UPI000D836759", "A0A2V3IZE8": "UPI000D819BF9"}
GC_NAME = {"A0A2V3IZY9": "AdoMetDC-ODC fusion", "A0A2V3IYX3": "standalone ODC-family (C360R)",
           "A0A2V3IKW4": "DAPDC-like", "A0A2V3IW11": "DAPDC-like", "A0A2V3IZE8": "agmatine iminohydrolase"}
MANUAL = [("GAHC05N6014 human ODC", "NBIV01000025.1", 53765, 54847, 41.7),
          ("GAHC05N6014 human ODC", "NBIV01000196.1", 11315, 12349, 27.0),
          ("GAHC05N6014 human ODC", "NBIV01000020.1", 93405, 93704, 31.4),
          ("GAKU2FA3014 G. gracilis ADC", "NBIV01000040.1", 46888, 47757, 24.1)]
ASKED = [("NBIV01000020.1", 93405, 93704), ("NBIV01000040.1", 46888, 47757)]
BLOSUM = substitution_matrices.load("BLOSUM62")


def aligner():
    return PairwiseAligner(mode="local", substitution_matrix=BLOSUM, open_gap_score=-11, extend_gap_score=-1)


def queries():
    f = next((ROOT / "data" / "p10").glob("uniparc_organism_id_448386*.json"))
    seqs = {e["uniParcId"]: e["sequence"]["value"] for e in json.loads(f.read_text(encoding="utf8"))}
    q = {acc: seqs[upi] for acc, upi in GC.items()}
    refs = {r.id.split("|")[1]: str(r.seq) for r in SeqIO.parse(ROOT / "data" / "references" / "decarboxylases.fasta", "fasta")}
    q["P11926"] = refs["P11926"]
    adc = next(SeqIO.parse(ROOT / "data" / "p27" / "adc_query_Gracilaria_gracilis_UPI00403B44F3.fasta", "fasta"))
    q["UPI00403B44F3"] = str(adc.seq)
    return q


def reference_set():
    refs = {}
    for r in SeqIO.parse(ROOT / "data" / "references" / "decarboxylases.fasta", "fasta"):
        refs[r.id.split("|")[1]] = (r.description.split(" ", 1)[1].split(" OS=")[0] + " / " +
                                    r.description.split("OS=")[1].split(" OX=")[0], str(r.seq))
    txt = json.loads((ROOT / "data" / "p10" / "extra_refs.json").read_text(encoding="utf8"))
    for block in txt.split(">")[1:]:
        head, *seq = block.strip().splitlines()
        acc = head.split("|")[1]
        if acc == "Q8VYF5":          # N-carbamoylputrescine amidase: not a decarboxylase
            continue
        refs[acc] = (head.split(" ", 1)[1].split(" OS=")[0] + " / " + head.split("OS=")[1].split(" OX=")[0], "".join(seq))
    return refs


def hashes(prot):
    a = S.AAIDX[np.frombuffer(prot.encode(), dtype=np.uint8)]
    n = len(a) - K + 1
    if n <= 0:
        return np.zeros(0, np.int64), np.zeros(0, bool)
    h = np.zeros(n, np.int64)
    ok = np.ones(n, bool)
    for j in range(K):
        col = a[j:j + n]
        h = h * 21 + col
        ok &= col < 20
    return h, ok


def nt_coords(frame, a0, a1, ntlen):
    """frame amino acids a0..a1 (1-based, inclusive) -> forward-strand nt start, end (1-based)."""
    f = int(frame[1])
    s, e = f + 3 * (a0 - 1), f - 1 + 3 * a1
    if frame[0] == "+":
        return s, e
    return ntlen - e + 1, ntlen - s + 1


def main():
    Q = queries()
    qh = {}
    for name, seq in Q.items():
        h, ok = hashes(seq)
        d = defaultdict(list)
        for i in np.nonzero(ok)[0]:
            d[int(h[i])].append(int(i))
        qh[name] = (d, np.array(sorted(d), dtype=np.int64))
    al = aligner()
    frames = []      # (contig, ntlen, frame, protein)
    for rec in SeqIO.parse(GENOME, "fasta"):
        for fr, prot in S.translate(str(rec.seq)):
            frames.append((rec.id, len(rec.seq), fr, prot))
    total_aa = sum(len(p) for *_, p in frames)
    print(f"NBIV01: {len(frames) // 6} contigs translated in 6 frames ({total_aa:,} aa)", flush=True)
    hits = []
    for name, seq in Q.items():
        t0 = time.time()
        d, keys = qh[name]
        ncl = 0
        for contig, ntlen, fr, prot in frames:
            h, ok = hashes(prot)
            m = np.nonzero(ok & np.isin(h, keys))[0]
            if len(m) < 2:
                continue
            tp, dg = [], []
            for p in m:
                for qp in d[int(h[p])]:
                    tp.append(p)
                    dg.append(p - qp)
            tp, dg = np.array(tp), np.array(dg)
            o = np.lexsort((tp, dg))
            tp, dg = tp[o], dg[o]
            two = (dg[1:] == dg[:-1]) & (tp[1:] - tp[:-1] <= DIAG_WIN) & (tp[1:] - tp[:-1] >= 1)
            seeds = np.unique(np.concatenate([tp[1:][two], tp[:-1][two]]))
            if len(seeds) == 0:
                continue
            groups, cur = [], [seeds[0]]
            for p in seeds[1:]:
                if p - cur[-1] > CLUSTER_GAP:
                    groups.append(cur)
                    cur = [p]
                else:
                    cur.append(p)
            groups.append(cur)
            for g in groups:
                lo, hi = max(0, int(g[0]) - PAD), min(len(prot), int(g[-1]) + PAD)
                tgt = prot[lo:hi]
                a = al.align(seq, tgt)[0]
                if a.score < 30:
                    continue
                ncl += 1
                ev = KAPPA * len(seq) * total_aa * np.exp(-LAMBDA * a.score)
                if ev > E_WEAK:
                    continue
                ident = cols = 0
                for (qs, qe), (ts, te) in zip(*a.aligned):
                    for i in range(qe - qs):
                        cols += 1
                        ident += seq[qs + i] == tgt[ts + i]
                q0, q1 = a.aligned[0][0][0] + 1, a.aligned[0][-1][1]
                t0a, t1a = lo + a.aligned[1][0][0] + 1, lo + a.aligned[1][-1][1]
                n0, n1 = nt_coords(fr, t0a, t1a, ntlen)
                hits.append({"query": name, "query_len": len(seq), "contig": contig, "frame": fr,
                             "nt_start": n0, "nt_end": n1, "frame_aa_start": t0a, "frame_aa_end": t1a,
                             "query_from": q0, "query_to": q1, "aligned_cols": cols,
                             "identity_pct": round(100 * ident / cols, 1), "sw_score": a.score,
                             "evalue": float(f"{ev:.2g}"), "confidence": "significant" if ev <= E_SIG else "weak"})
        print(f"{name}: {sum(h['query'] == name for h in hits)} hits with E <= {E_WEAK} "
              f"({ncl} windows aligned, {time.time() - t0:.0f} s)", flush=True)
    hits.sort(key=lambda h: (h["contig"], h["nt_start"]))
    write(RES / "p28_hits.tsv", hits)

    # ---- loci
    sig = [h for h in hits if h["confidence"] == "significant"]
    loci = []
    for h in sorted(sig, key=lambda h: (h["contig"], h["frame"][0], h["nt_start"])):
        L = loci[-1] if loci else None
        if L and L["contig"] == h["contig"] and L["strand"] == h["frame"][0] and h["nt_start"] <= L["nt_end"] + 300:
            L["nt_end"] = max(L["nt_end"], h["nt_end"])
            L["hits"].append(h)
        else:
            loci.append({"contig": h["contig"], "strand": h["frame"][0], "nt_start": h["nt_start"],
                         "nt_end": h["nt_end"], "hits": [h]})
    rows = []
    for k, L in enumerate(loci, 1):
        best_self = None
        for h in L["hits"]:
            if h["query"] in GC and h["identity_pct"] >= 98:
                cov = (h["query_to"] - h["query_from"] + 1) / h["query_len"]
                if best_self is None or cov > best_self[1]:
                    best_self = (h, cov)
        if best_self:
            h, cov = best_self
            gene = f"{h['query']} ({GC_NAME[h['query']]})"
            conf = (f"certain: own sequence {h['identity_pct']} % over query {h['query_from']}-{h['query_to']} of "
                    f"{h['query_len']}" + ("" if cov >= 0.9 else " (partial)"))
        else:
            gene, conf = "UNASSIGNED", "no G. chorda protein aligns here at >= 98 %"
        others = "; ".join(f"{h['query']} {h['identity_pct']}% q{h['query_from']}-{h['query_to']} E{h['evalue']}"
                           for h in sorted(L["hits"], key=lambda h: -h["sw_score"]))
        mans = [f"{m[0]} @{m[2]}-{m[3]} {m[4]}%" for m in MANUAL
                if m[1] == L["contig"] and m[2] <= L["nt_end"] + 300 and m[3] >= L["nt_start"] - 300]
        rows.append({"locus": f"L{k}", "contig": L["contig"], "strand": L["strand"], "nt_start": L["nt_start"],
                     "nt_end": L["nt_end"], "assigned_protein": gene, "assignment_confidence": conf,
                     "manual_blast_hits_here": "; ".join(mans) or "-", "all_query_hits": others})
    for m in MANUAL:
        if not any(r["contig"] == m[1] and m[2] <= r["nt_end"] + 300 and m[3] >= r["nt_start"] - 300 for r in rows):
            rows.append({"locus": "manual-only", "contig": m[1], "strand": "?", "nt_start": m[2], "nt_end": m[3],
                         "assigned_protein": "UNASSIGNED", "assignment_confidence": "manual BLAST hit not found by scan",
                         "manual_blast_hits_here": f"{m[0]} @{m[2]}-{m[3]} {m[4]}%", "all_query_hits": "-"})
    write(RES / "p28_loci.tsv", rows)
    for r in rows:
        print(f"{r['locus']:5s} {r['contig']} {r['strand']} {r['nt_start']}-{r['nt_end']}  {r['assigned_protein']}  "
              f"| manual: {r['manual_blast_hits_here']}", flush=True)

    # ---- characterise
    frames_by = {(c, fr): (n, p) for c, n, fr, p in frames}
    targets = [(r["locus"], r["contig"], r["nt_start"], r["nt_end"]) for r in rows if r["assigned_protein"] == "UNASSIGNED"]
    targets += [("asked", c, a, b) for c, a, b in ASKED]
    refs = reference_set()
    out = []
    for lab, contig, a, b in targets:
        cand = [h for h in hits if h["contig"] == contig and h["nt_start"] <= b and h["nt_end"] >= a]
        if not cand:
            out.append({"target": lab, "contig": contig, "nt": f"{a}-{b}", "note": "no scan hit overlaps"})
            continue
        h = max(cand, key=lambda h: h["sw_score"])
        ntlen, prot = frames_by[(contig, h["frame"])]
        s, e = h["frame_aa_start"] - 1, h["frame_aa_end"]
        while s > 0 and prot[s - 1] != "*":
            s -= 1
        while e < len(prot) and prot[e] != "*":
            e += 1
        orf = prot[s:e]
        n0, n1 = nt_coords(h["frame"], s + 1, e, ntlen)
        al2 = aligner()
        sims = []
        for acc, (desc, rs) in refs.items():
            x = al2.align(orf, rs)[0]
            idn = cols = 0
            for (qs, qe), (ts, te) in zip(*x.aligned):
                for i in range(qe - qs):
                    cols += 1
                    idn += orf[qs + i] == rs[ts + i]
            sims.append((x.score, acc, desc, round(100 * idn / cols, 1) if cols else 0, cols))
        sims.sort(reverse=True)
        # residues at human ODC K69 and C360
        hod = refs["P11926"][1]
        x = al2.align(orf, hod)[0]
        pos = {}
        for (qs, qe), (ts, te) in zip(*x.aligned):
            for i in range(qe - qs):
                pos[ts + i + 1] = (orf[qs + i], qs + i + 1)
        k69 = pos.get(69, ("not aligned", ""))
        c360 = pos.get(360, ("not aligned", ""))
        pf = hmmscan(f"{lab}_{contig}_{a}", orf)
        out.append({"target": lab, "contig": contig, "nt": f"{a}-{b}", "best_hit_query": h["query"],
                    "best_hit_identity": h["identity_pct"], "frame": h["frame"], "orf_nt": f"{n0}-{n1}",
                    "orf_len_aa": len(orf), "orf_protein": orf,
                    "nearest_reference": f"{sims[0][1]} {sims[0][2]} ({sims[0][3]} % over {sims[0][4]})",
                    "next_references": "; ".join(f"{s_[1]} {s_[3]}%/{s_[4]}" for s_ in sims[1:4]),
                    "pfam_hmmscan": pf, "human_ODC_K69": f"{k69[0]}{k69[1]}", "human_ODC_C360": f"{c360[0]}{c360[1]}"})
        print(f"{lab} {contig}:{a}-{b} -> {h['query']} {h['identity_pct']}% | ORF {len(orf)} aa | nearest "
              f"{out[-1]['nearest_reference']} | Pfam {pf} | K69 {out[-1]['human_ODC_K69']} C360 "
              f"{out[-1]['human_ODC_C360']}", flush=True)
    write(RES / "p28_characterise.tsv", out)


def hmmscan(tag, seq):
    tag = re.sub(r"[^A-Za-z0-9_.-]", "_", tag)
    cache = DATA / f"hmmscan_{tag}.tsv"
    (DATA / f"hmmscan_{tag}.fasta").write_text(f">{tag}\n{seq}\n", encoding="utf8")
    if not cache.exists():
        B = "https://www.ebi.ac.uk/Tools/hmmer/api/v1"
        body = json.dumps({"database": "pfam", "input": f">q\n{seq.replace('*', '')}"}).encode()
        req = urllib.request.Request(f"{B}/search/hmmscan", data=body, method="POST",
                                     headers={**UA, "Content-Type": "application/json"})
        jid = json.loads(urllib.request.urlopen(req, timeout=120).read())["id"]
        for _ in range(60):
            st = json.loads(urllib.request.urlopen(urllib.request.Request(f"{B}/search/{jid}", headers=UA),
                                                   timeout=60).read())
            if st["task"]["status"] in ("SUCCESS", "FAILURE"):
                break
            time.sleep(5)
        if st["task"]["status"] != "SUCCESS":
            return f"hmmscan failed ({st['task']['status']})"
        if st.get("number_of_hits", 0) == 0:
            cache.write_text("no Pfam hit\n", encoding="utf8")
        else:
            urllib.request.urlopen(urllib.request.Request(f"{B}/download/{jid}/tsv", data=b"", method="POST",
                                                          headers=UA), timeout=60)
            txt = urllib.request.urlopen(urllib.request.Request(f"{B}/download/{jid}/tsv", headers=UA),
                                         timeout=60).read().decode()
            cache.write_text(txt, encoding="utf8")
    lines = cache.read_text(encoding="utf8").strip().splitlines()
    if len(lines) < 2:
        return "none significant"
    return "; ".join(f"{c[1]} {c[0]} {c[3]}-{c[4]} E={c[10]}" for c in (l.split("\t") for l in lines[1:]))


def write(path, rows):
    if not rows:
        path.write_text("", encoding="utf8")
        return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(path, flush=True)


if __name__ == "__main__":
    main()
