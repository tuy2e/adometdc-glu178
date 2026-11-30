"""p31 item 2: pyruvoyl-type arginine decarboxylase (PF01862 / PF02675) in Gracilariopsis chorda (taxon 448386).

(a) UniParc REST: taxonomy_id:448386 AND feature_id:<PF>, for PF01862 and PF02675. Controls for the query itself:
    the same syntax must return A0A2V3IZY9 for taxonomy_id:448386 AND feature_id:PF01536, Q57764 for
    taxonomy_id:243232 (M. jannaschii) AND feature_id:PF01862, and >= 1 entry for taxonomy_id:224308 (B. subtilis 168)
    AND feature_id:PF02675.
(b) Six-frame scan of NBIV01 (GCA_003194525.1) with scripts/p27_genome_scan.py's scan() and align() (exact 5-mer
    seeds, top windows by distinct 5-mers, Smith-Waterman). Imported, not modified; results/p27_genome_scan.tsv is not
    touched. POSITIVE CONTROL FIRST: the fusion A0A2V3IZY9 must come back at 100 % on NBIV01000020.1; if it does not,
    the pyruvoyl queries are not run.
    Pyruvoyl references (UniProt reviewed): Q57764 PvlArgDC M. jannaschii (PF01862), Q9UWU1 ADC S. solfataricus
    (PF02675, AdoMetDC-derived), Q9Z6M7 AaxB Chlamydia pneumoniae (PF01862).
    Every query/frame window of the top TOP is aligned; nothing is filtered out.

Run:  py -3.12 p31_pyruvoyl_adc.py
Writes data/p31_pyruvoyl/uniparc_*.tsv, data/p31_pyruvoyl/refs.fasta, data/p31_pyruvoyl/p31_pyruvoyl_scan.tsv,
       data/p31_pyruvoyl/CONTROL_STATUS.txt
"""
import csv
import sys
import time
import urllib.parse
import urllib.request

import p27_genome_scan as S

sys.stdout.reconfigure(encoding="utf8")
OUT = S.ROOT / "data" / "p31_pyruvoyl"
OUT.mkdir(parents=True, exist_ok=True)
UA = {"User-Agent": "adometdc-dataset-survey/1.0"}
ACC = "GCA_003194525.1"
REFS = ["Q57764", "Q9UWU1", "Q9Z6M7"]


def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r:
        return r.read().decode(), r.headers.get("X-Total-Results")


def uniparc(query, tag):
    url = ("https://rest.uniprot.org/uniparc/search?" +
           urllib.parse.urlencode({"query": query, "fields": "upi,accession,organism,length", "format": "tsv", "size": 500}))
    txt, n = get(url)
    (OUT / f"uniparc_{tag}.tsv").write_text(txt, encoding="utf8")
    rows = txt.strip().splitlines()[1:]
    time.sleep(1)
    return int(n), rows


def part_a():
    print("(a) UniParc", flush=True)
    checks = [("control_Gchorda_PF01536", "taxonomy_id:448386 AND feature_id:PF01536", lambda n, r: any("A0A2V3IZY9" in x for x in r)),
              ("control_Mjannaschii_PF01862", "taxonomy_id:243232 AND feature_id:PF01862", lambda n, r: any("Q57764" in x for x in r)),
              ("control_Bsubtilis_PF02675", "taxonomy_id:224308 AND feature_id:PF02675", lambda n, r: n >= 1)]
    ok = True
    for tag, q, test in checks:
        n, rows = uniparc(q, tag)
        passed = test(n, rows)
        ok &= passed
        print(f"  {tag}: {q} -> {n} entries {'PASS' if passed else 'FAIL'}: {[x.split(chr(9))[:2] for x in rows[:3]]}", flush=True)
    res = {}
    for pf in ("PF01862", "PF02675"):
        n, rows = uniparc(f"taxonomy_id:448386 AND feature_id:{pf}", f"Gchorda_{pf}")
        res[pf] = (n, rows)
        print(f"  G. chorda {pf}: {n} entries {rows}", flush=True)
    return ok, res


def refs():
    seqs = {}
    for a in REFS:
        txt, _ = get(f"https://rest.uniprot.org/uniprotkb/{a}.fasta")
        head, *body = txt.strip().splitlines()
        seqs[a] = (head[1:], "".join(body))
        time.sleep(1)
    with open(OUT / "refs.fasta", "w", encoding="utf8") as fh:
        for a, (h, s) in seqs.items():
            fh.write(f">{h}\n{s}\n")
    return seqs


def run(name, q, top):
    ws = S.scan(ACC, q)
    rows = []
    for rank, (nseed, sid, frame, p0, p1, prot) in enumerate(ws[:top], 1):
        lo, hi = max(0, p0 - 400), min(len(prot), p1 + 400)
        score, ident, cols, qcov, tcov, _ = S.align(q, prot[lo:hi])
        rows.append({"query": name, "query_len": len(q), "rank": rank, "scaffold": sid, "frame": frame,
                     "distinct_query_5mers": nseed, "query_from": qcov[0], "query_to": qcov[1], "aligned_cols": cols,
                     "identity_pct": round(100 * ident / cols, 1) if cols else "", "sw_score": score,
                     "frame_aa_from": lo + tcov[0] + 1, "frame_aa_to": lo + tcov[1]})
        r = rows[-1]
        print(f"  {name} #{rank} {sid} {frame} 5mers={nseed} q {qcov[0]}-{qcov[1]}/{len(q)} cols={cols} "
              f"id={r['identity_pct']}% score={score:.0f}", flush=True)
    print(f"  {name}: {len(ws)} windows with >= 3 seed hits in total", flush=True)
    return rows, len(ws)


def main():
    ok_a, res = part_a()
    seqs = refs()
    print("(b) NBIV01 scan; control first", flush=True)
    crow, _ = run("CONTROL_A0A2V3IZY9", S.query_seq(), 3)
    best = crow[0] if crow else {}
    ok_b = (best.get("scaffold") == "NBIV01000020.1" and best.get("identity_pct") == 100.0
            and best.get("query_from") == 1 and best.get("query_to") == 730)
    status = (f"(a) UniParc query controls: {'PASSED' if ok_a else 'FAILED'}\n"
              f"(b) scanner control: {'PASSED' if ok_b else 'FAILED'} - best window {best.get('scaffold')} "
              f"{best.get('frame')} query {best.get('query_from')}-{best.get('query_to')} identity {best.get('identity_pct')} %\n")
    (OUT / "CONTROL_STATUS.txt").write_text(status, encoding="utf8")
    print(status, flush=True)
    rows = list(crow)
    if ok_b:
        for a, (h, s) in seqs.items():
            r, nwin = run(a, s, S.TOP)
            rows += r or [{"query": a, "query_len": len(s), "rank": "", "scaffold": "no window with >= 3 seeds"}]
    else:
        print("scanner control FAILED - pyruvoyl queries not run", flush=True)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(OUT / "p31_pyruvoyl_scan.tsv", "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(OUT / "p31_pyruvoyl_scan.tsv", flush=True)


if __name__ == "__main__":
    main()
