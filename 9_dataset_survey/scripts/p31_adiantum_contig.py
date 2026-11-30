"""p31 item 8: where does TSA contig GLJD01021603.1 come from? blastn it and three unrelated contigs from the same TSA
project (GLJD01) against the Adiantum capillus-veneris WGS genome (JABFUD02), as the web search did (database
"wgs (WGS_VDB://JABFUD02)", RID GAMFFYRW016).

NCBI BLAST URL API, one search at a time, polled every 60 s, no email or personal identifier sent:
  PROGRAM=blastn  DATABASE=WGS_VDB://JABFUD02  HITLIST_SIZE=20  FORMAT_TYPE=XML
POSITIVE CONTROL FIRST: the genome's own fusion locus, JABFUD020000010.1:56,240,364-56,241,020 (657 nt, from
data/p25_blast_results/README.md, RID GAMFFYRW016), fetched by efetch, must come back at 100 % on
JABFUD020000010.1 at those coordinates. If it does not, the TSA contigs are not searched.
Contig sequences: data/p31_adiantum/*.gb (efetch, saved as-is).
Per query: best subject, identity, alignment length, query coverage (union of HSPs on the best subject / query length).

Run:  py -3.12 p31_adiantum_contig.py
Writes data/p31_blast/p31a_*.xml/.rid, data/p31_adiantum/p31_adiantum_blastn.tsv, data/p31_adiantum/CONTROL_STATUS.txt
"""
import csv
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

from Bio import SeqIO

import p31_junction_rna as J

sys.stdout.reconfigure(encoding="utf8")
D = J.DATA / "p31_adiantum"
DB = "WGS_VDB://JABFUD02"
CONTIGS = ["GLJD01021603.1", "GLJD01000100.1", "GLJD01005000.1", "GLJD01015000.1"]
CTRL = ("JABFUD020000010.1", 56240364, 56241020)


def blastn(name, seq):
    base = J.RAW / f"p31a_{name}"
    xml = base.with_suffix(".xml")
    if xml.exists():
        return xml.read_text(encoding="utf8")
    form = {"CMD": "Put", "PROGRAM": "blastn", "DATABASE": DB, "QUERY": seq, "HITLIST_SIZE": 20,
            "TOOL": "adometdc-dataset-survey"}
    body = J.http(J.BLAST, urllib.parse.urlencode(form).encode())
    rid = re.search(r"RID = (\S+)", body)
    if not rid:
        raise RuntimeError(f"no RID:\n{body[:1500]}")
    rid = rid.group(1)
    base.with_suffix(".rid").write_text(f"{rid}\t{DB}\t{time.strftime('%Y-%m-%d %H:%M:%S')}\n")
    print(f"  {name}: RID {rid}", flush=True)
    t0 = time.time()
    while True:
        time.sleep(60)
        info = J.http(f"{J.BLAST}?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}")
        st = (re.search(r"Status=(\w+)", info) or [None, "?"])[1]
        print(f"    RID {rid} t={int(time.time() - t0)} s: Status={st}", flush=True)
        if st == "READY":
            break
        if st in ("FAILED", "UNKNOWN") or time.time() - t0 > 3600:
            return None
    out = J.http(f"{J.BLAST}?CMD=Get&FORMAT_TYPE=XML&RID={rid}")
    if "<BlastOutput" not in out:
        return None
    xml.write_text(out, encoding="utf8")
    return out


def summarise(name, qlen, xml):
    root = ET.fromstring(xml)
    hits = []
    for h in root.iter("Hit"):
        hsps = [{k: p.findtext(f"Hsp_{k}") for k in ("query-from", "query-to", "hit-from", "hit-to", "identity",
                                                     "align-len", "evalue", "bit-score")} for p in h.iter("Hsp")]
        cov = set()
        for x in hsps:
            cov.update(range(int(x["query-from"]), int(x["query-to"]) + 1))
        best = max(hsps, key=lambda x: float(x["bit-score"]))
        ident = sum(int(x["identity"]) for x in hsps)
        alen = sum(int(x["align-len"]) for x in hsps)
        hits.append({"query": name, "query_len": qlen, "database": root.findtext("BlastOutput_db"),
                     "subject": h.findtext("Hit_accession"), "subject_def": h.findtext("Hit_def"),
                     "n_hsps": len(hsps), "query_cov_pct": round(100 * len(cov) / qlen, 1),
                     "identity_pct_all_hsps": round(100 * ident / alen, 1), "best_hsp_q": f"{best['query-from']}-{best['query-to']}",
                     "best_hsp_s": f"{best['hit-from']}-{best['hit-to']}", "best_hsp_identity_pct":
                     round(100 * int(best["identity"]) / int(best["align-len"]), 1), "best_hsp_len": best["align-len"],
                     "best_evalue": best["evalue"], "best_bits": best["bit-score"]})
    hits.sort(key=lambda r: -float(r["best_bits"]))
    return hits


def main():
    ctrl_seq = J.http("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(
        {"db": "nuccore", "id": CTRL[0], "seq_start": CTRL[1], "seq_stop": CTRL[2], "rettype": "fasta",
         "tool": "adometdc-dataset-survey"}))
    (D / "control_JABFUD020000010_fusion_locus.fasta").write_text(ctrl_seq, encoding="utf8")
    cseq = "".join(ctrl_seq.split("\n")[1:])
    print(f"control locus {CTRL}: {len(cseq)} nt", flush=True)
    xml = blastn("CONTROL_fusion_locus", cseq)
    rows = summarise("CONTROL_fusion_locus", len(cseq), xml) if xml else []
    b = rows[0] if rows else {}
    ok = (b.get("subject", "").startswith("JABFUD020000010") and b.get("best_hsp_identity_pct") == 100.0
          and b.get("query_cov_pct") == 100.0
          and sorted(map(int, b.get("best_hsp_s", "0-0").split("-"))) == [CTRL[1], CTRL[2]])
    msg = f"{'PASSED' if ok else 'FAILED'}: control best hit {b.get('subject')} {b.get('best_hsp_s')} " \
          f"{b.get('best_hsp_identity_pct')} % cov {b.get('query_cov_pct')} %"
    print(msg, flush=True)
    (D / "CONTROL_STATUS.txt").write_text(msg + "\n", encoding="utf8")
    if not ok:
        return
    out = rows[:3]
    for c in CONTIGS:
        rec = SeqIO.read(D / f"{c}.gb", "genbank")
        xml = blastn(c, str(rec.seq))
        if xml is None:
            out.append({"query": c, "query_len": len(rec), "subject": "search did not complete"})
            continue
        hs = summarise(c, len(rec), xml)
        out += hs[:3] or [{"query": c, "query_len": len(rec), "subject": "no hits"}]
        for h in hs[:3]:
            print(f"  {c} ({len(rec)} nt) -> {h['subject']} cov {h['query_cov_pct']} % id {h['identity_pct_all_hsps']} % "
                  f"best HSP {h['best_hsp_q']} / {h['best_hsp_s']} {h['best_hsp_identity_pct']} % E {h['best_evalue']}",
                  flush=True)
    keys = list(dict.fromkeys(k for r in out for k in r))
    with open(D / "p31_adiantum_blastn.tsv", "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    print(D / "p31_adiantum_blastn.tsv", flush=True)


if __name__ == "__main__":
    main()
