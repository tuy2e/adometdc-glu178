"""p31 item 1: junction transcript evidence for the seven fusions whose linker holds a predicted intron.

Queue: 1_reports/CLAUDE_CODE_QUEUE.md item 1. Recipe (p14/p22): last 60 residues of the AdoMetDC Pfam match + the
whole linker + first 60 residues of the PLP-decarboxylase Pfam match. Sequences from the UniParc cache
(data/p10/uniparc__feature_id_PF01536_*.json); boundaries (adometdc_end, plp_start) from results/p7_linkers.tsv,
which is what p14/p22 used (results/p10_all_fusions.tsv has no Pfam span columns). The cache's own Pfam spans are
printed next to them as a cross-check.

NCBI BLAST URL API, one search at a time, status polled every 60 s:
  PROGRAM=tblastn  DATABASE=tsa_nt  ENTREZ_QUERY="<genus>"[ORGN]  HITLIST_SIZE=100  FORMAT_TYPE=XML
No email or personal identifier is sent (Tuy's standing rule; TOOL= names the script only).
Every RID is saved next to its XML in data/p31_blast/.

POSITIVE CONTROL FIRST: the Klebsormidium query (data/p22_tblastn_queries/02_...A0A1Y1HLG4.txt), genus
Klebsormidium. On the web form it returned full-length single-HSP hits on JO257453.1, GBSO01022698.1 and
GFXY01006605.1 (three TSA projects; data/p25_blast_results/G9RH0YUR014). The control passes only if this run
finds a single HSP running from the AdoMetDC segment through the whole linker into the PLP segment on subjects
from >= 3 different TSA projects. If it does not, the run STOPS: no species searches, no results table.

Classes per subject (same as p15): positive (one HSP from AdoMetDC segment into PLP segment), both_sides_split,
adometdc_only, odc_only, linker_only. Only 'positive' counts.

Run:  py -3.12 p31_junction_rna.py            (resumes: a search whose XML exists is not resubmitted)
      py -3.12 p31_junction_rna.py --control  (control only)
Writes data/p31_blast/p31j_*.xml/.rid, data/p31_blast/p31_junction_queries.fasta,
       results/p31_junction_rna.tsv (only if the control passed)
"""
import csv
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

from p2_fetch_annotations import DATA, RESULTS

sys.stdout.reconfigure(encoding="utf8")
RAW = DATA / "p31_blast"
RAW.mkdir(parents=True, exist_ok=True)
BLAST = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
UA = {"User-Agent": "adometdc-dataset-survey/1.0"}
DB, POLL, HITLIST, TIMEOUT = "tsa_nt", 60, 100, 3600
FUSIONS = [("A0AAV8UZF7", "Rhodosorus marinus"), ("A0AAW1PYA1", "Myrmecia bisecta"),
           ("A0A2P6V5T4", "Micractinium conductrix"), ("A0AAD9ING6", "Prototheca wickerhamii"),
           ("A0AAW1T1C3", "Apatococcus fuscideae"), ("A0AAW1STH3", "Apatococcus fuscideae"),
           ("A0A0G4EYD2", "Vitrella brassicaformis")]
CONTROL_EXPECTED = {"JO257453.1", "GBSO01022698.1", "GFXY01006605.1"}


def http(url, data=None, tries=5):
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data, headers=UA), timeout=120) as r:
                return r.read().decode("utf8", "replace")
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as e:
            print(f"    {type(e).__name__}: {e}; retry in {60 * (k + 1)} s", flush=True)
            time.sleep(60 * (k + 1))
    raise RuntimeError(f"gave up: {url}")


def build_queries():
    link = {r["accession"]: r for r in csv.DictReader(open(RESULTS / "p7_linkers.tsv", encoding="utf8"), delimiter="\t")}
    cache = json.loads(next((DATA / "p10").glob("uniparc__feature_id_PF01536_*.json")).read_text(encoding="utf8"))
    by_acc = {a: e for e in cache for a in e.get("uniProtKBAccessions", [])}
    qs = []
    for acc, org in FUSIONS:
        e = by_acc[acc]
        s = e["sequence"]["value"]
        a_end, p_start = int(link[acc]["adometdc_end"]), int(link[acc]["plp_start"])
        if s[a_end:p_start - 1] != link[acc]["linker_seq"]:
            raise SystemExit(f"{acc}: UniParc sequence does not match the p7 linker - stop")
        pf = {f["databaseId"]: [(l["start"], l["end"]) for l in f["locations"]] for f in e["sequenceFeatures"]
              if f.get("database") == "Pfam"}
        start = max(0, a_end - 60)
        q = s[start:p_start - 1 + 60]
        n_ado = a_end - start
        n_lin = p_start - a_end - 1
        qs.append({"id": acc, "organism": org, "genus": org.split()[0], "seq": q, "L": len(q),
                   "ado": (1, n_ado), "linker": (n_ado + 1, n_ado + n_lin), "odc": (n_ado + n_lin + 1, len(q)),
                   "protein_len": len(s), "uniparc": e["uniParcId"], "p7": (a_end, p_start), "pfam_cache": pf})
        print(f"{acc} {org}: protein {len(s)} aa ({e['uniParcId']}); p7 AdoMetDC end {a_end}, PLP start {p_start}; "
              f"query {len(q)} aa = {n_ado}/{n_lin}/{len(q) - n_ado - n_lin}; cache Pfam {pf}", flush=True)
    return qs


def control_query():
    f = DATA / "p22_tblastn_queries" / "02_Klebsormidium_nitens_A0A1Y1HLG4.txt"
    s = "".join(f.read_text().split())
    assert len(s) == 225
    return {"id": "CONTROL_A0A1Y1HLG4", "organism": "Klebsormidium nitens", "genus": "Klebsormidium", "seq": s,
            "L": 225, "ado": (1, 60), "linker": (61, 165), "odc": (166, 225)}


def run_blast(q, entrez):
    base = RAW / f"p31j_{q['id']}__{entrez.split('[')[0].strip(chr(34)).replace(' ', '_') or 'none'}"
    xml = base.with_suffix(".xml")
    if xml.exists():
        return xml.read_text(encoding="utf8"), base.with_suffix(".rid").read_text().split("\t")[0]
    form = {"CMD": "Put", "PROGRAM": "tblastn", "DATABASE": DB, "QUERY": q["seq"], "HITLIST_SIZE": HITLIST,
            "TOOL": "adometdc-dataset-survey"}
    if entrez:
        form["ENTREZ_QUERY"] = entrez
    body = http(BLAST, urllib.parse.urlencode(form).encode())
    rid = re.search(r"RID = (\S+)", body)
    rtoe = re.search(r"RTOE = (\d+)", body)
    if not rid:
        raise RuntimeError(f"no RID returned:\n{body[:2000]}")
    rid = rid.group(1)
    base.with_suffix(".rid").write_text(f"{rid}\t{entrez}\t{time.strftime('%Y-%m-%d %H:%M:%S')}\n")
    print(f"  {q['id']}: submitted RID {rid}, RTOE {rtoe.group(1) if rtoe else '?'} s, entrez {entrez}", flush=True)
    t0 = time.time()
    while True:
        time.sleep(POLL)
        info = http(f"{BLAST}?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}")
        st = re.search(r"Status=(\w+)", info)
        st = st.group(1) if st else "?"
        print(f"    RID {rid} t={int(time.time() - t0)} s: Status={st}", flush=True)
        if st == "READY":
            break
        if st in ("FAILED", "UNKNOWN"):
            return None, f"{rid} status {st}"
        if time.time() - t0 > TIMEOUT:
            return None, f"{rid} still WAITING after {TIMEOUT // 60} min"
    out = http(f"{BLAST}?CMD=Get&FORMAT_TYPE=XML&RID={rid}")
    if "<BlastOutput" not in out:
        return None, f"{rid}: READY but no XML report ({out[:200]!r})"
    xml.write_text(out, encoding="utf8")
    return out, rid


def parse(xml_text):
    root = ET.fromstring(xml_text)
    hits = []
    for h in root.iter("Hit"):
        hsps = []
        for p in h.iter("Hsp"):
            g = lambda k: p.findtext(f"Hsp_{k}")
            hsps.append({"qf": int(g("query-from")), "qt": int(g("query-to")), "hf": int(g("hit-from")),
                         "ht": int(g("hit-to")), "e": float(g("evalue")), "bits": float(g("bit-score")),
                         "ident": int(g("identity")), "alen": int(g("align-len")), "gaps": int(g("gaps") or 0)})
        hits.append({"acc": h.findtext("Hit_accession"), "def": h.findtext("Hit_def"), "len": int(h.findtext("Hit_len")),
                     "hsps": hsps})
    return root.findtext("BlastOutput_db"), hits


def classify(q, hit):
    ins = lambda x, s: s[0] <= x <= s[1]
    cov = lambda h, s: h["qf"] <= s[1] and h["qt"] >= s[0]
    full = [h for h in hit["hsps"] if ins(h["qf"], q["ado"]) and ins(h["qt"], q["odc"])]
    if full:
        return "positive", max(full, key=lambda h: h["bits"])
    best = max(hit["hsps"], key=lambda h: h["bits"])
    a = any(cov(h, q["ado"]) for h in hit["hsps"])
    o = any(cov(h, q["odc"]) for h in hit["hsps"])
    return ("both_sides_split" if a and o else "adometdc_only" if a else "odc_only" if o else "linker_only"), best


def rows_for(q, hits, rid, db, entrez):
    out = []
    for hit in hits:
        cls, h = classify(q, hit)
        out.append({"query": q["id"], "organism": q["organism"], "entrez": entrez, "rid": rid, "database": db,
                    "class": cls, "subject": hit["acc"], "tsa_project": hit["acc"][:6] if re.match(r"[A-Z]{4}\d{2}", hit["acc"]) else hit["acc"],
                    "subject_def": hit["def"], "subject_len": hit["len"], "hsp_query": f"{h['qf']}-{h['qt']}",
                    "query_len": q["L"], "pct_identity": round(100 * h["ident"] / h["alen"], 1), "evalue": h["e"],
                    "bits": h["bits"], "hsp_subject": f"{h['hf']}-{h['ht']}", "n_hsps": len(hit["hsps"])})
    return out


def write(rows, name):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(RESULTS / name, "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(RESULTS / name, flush=True)


def main():
    qs = build_queries()
    with open(RAW / "p31_junction_queries.fasta", "w", encoding="utf8") as fh:
        for q in [control_query()] + qs:
            fh.write(f">{q['id']} {q['organism']} AdoMetDC {q['ado']} linker {q['linker']} PLP {q['odc']}\n{q['seq']}\n")
    print(RAW / "p31_junction_queries.fasta", flush=True)

    c = control_query()
    entrez = f'"{c["genus"]}"[ORGN]'
    xml, rid = run_blast(c, entrez)
    if xml is None:
        print(f"CONTROL FAILED: search did not complete ({rid}). Stopping item 1; no results table written.", flush=True)
        (RAW / "p31j_CONTROL_STATUS.txt").write_text(f"FAILED: search did not complete: {rid}\n", encoding="utf8")
        return
    db, hits = parse(xml)
    crows = rows_for(c, hits, rid, db, entrez)
    for r in crows:
        print(f"  control {r['class']:16s} {r['subject']:16s} {r['hsp_query']:8s} {r['pct_identity']} % E {r['evalue']:.2g} "
              f"{r['subject_def'][:70]}", flush=True)
    pos = [r for r in crows if r["class"] == "positive"]
    projects = {r["tsa_project"] for r in pos}
    found = {r["subject"] for r in pos}
    ok = len(projects) >= 3
    msg = (f"database {db}; {len(hits)} subjects; {len(pos)} single-HSP junction positives from {len(projects)} TSA "
           f"projects {sorted(projects)}; expected subjects found: {sorted(found & CONTROL_EXPECTED)}, "
           f"missing: {sorted(CONTROL_EXPECTED - found)}")
    print(("CONTROL PASSED: " if ok else "CONTROL FAILED: ") + msg, flush=True)
    (RAW / "p31j_CONTROL_STATUS.txt").write_text(("PASSED: " if ok else "FAILED: ") + msg + "\n", encoding="utf8")
    write(crows, "p31_junction_rna_control.tsv")
    if not ok or "--control" in sys.argv:
        return

    rows = []
    for q in qs:
        entrez = f'"{q["genus"]}"[ORGN]'
        xml, rid = run_blast(q, entrez)
        if xml is None:
            print(f"  {q['id']}: search did not complete ({rid})", flush=True)
            rows.append({"query": q["id"], "organism": q["organism"], "entrez": entrez, "rid": rid.split()[0],
                         "class": f"search did not complete: {rid}"})
            continue
        db, hits = parse(xml)
        print(f"  {q['id']} {q['organism']}: {len(hits)} subjects", flush=True)
        rr = rows_for(q, hits, rid, db, entrez) or [{"query": q["id"], "organism": q["organism"], "entrez": entrez,
                                                      "rid": rid, "database": db, "class": "no hits"}]
        for r in rr:
            print(f"    {r['class']:16s} {r.get('subject', '')} {r.get('hsp_query', '')} {r.get('pct_identity', '')} "
                  f"{r.get('subject_def', '')[:70]}", flush=True)
        rows += rr
    write(rows, "p31_junction_rna.tsv")


if __name__ == "__main__":
    main()
