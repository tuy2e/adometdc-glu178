"""p38 item D: sweep 1_reports/*.md and 9_dataset_survey/results/*.md for statements about what a file, script or
table contains, and check each mechanically checkable one against the file itself.

Claim types extracted (per line of each report):
  A  file reference  `name.ext`            -> the file exists somewhere in the repo (by basename, or by path)
  B  quoted text attributed to a file      -> a line names a file AND quotes text ("..." / “...” of >= 12 chars);
                                              the quote (markdown/whitespace normalised) must occur in that file
  C  column claim                          -> a line names a .tsv AND a backticked column-like token next to the
                                              word "column(s)"; the token must be (or not be, if the line says
                                              "has no"/"no ... column") in the table header
  D  run-status claim                      -> a line names a .py AND says "not run", "never run", "not yet run";
                                              checked against the outputs named in that script's docstring
                                              ("Writes ..."): if they exist, the claim is contradicted
Every extracted claim is written with its verdict: supported / CONTRADICTED / unverifiable (+ reason).
POSITIVE CONTROL FIRST: three planted claims with known answers must get the right verdict:
  - B: "p27_genome_scan.py" quoted as "only sensitive above about 50 %" -> CONTRADICTED (p31 error, re-planted)
  - B: "p27_genome_scan.py" quoted as "exact 5-mer matches to the query protein" -> supported
  - C: "p10_all_fusions.tsv" with column `adometdc_end` claimed present -> CONTRADICTED (p31 error, re-planted)
  - D: "q3_fusion_gene_models.py" "never run" -> CONTRADICTED
If any control is misjudged, no sweep result is written.

Run:  py -3.12 p38d_claim_sweep.py
Writes data/p38d/claims.tsv, data/p38d/CONTROL_STATUS.txt
"""
import csv
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf8")
REPO = Path(__file__).resolve().parent.parent.parent
SURVEY = REPO / "9_dataset_survey"
OUT = SURVEY / "data" / "p38d"
OUT.mkdir(parents=True, exist_ok=True)
REPORTS = sorted((REPO / "1_reports").glob("*.md")) + sorted((SURVEY / "results").glob("*.md"))
SKIP_DIRS = {".git", "node_modules"}   # large files are skipped by size below
FILE_RE = re.compile(r"`([A-Za-z0-9_.*<>/\\-]+\.(?:py|tsv|md|fasta|json|txt|nwk|csv|pdb|gb|embl|xml))`")
QUOTE_RE = re.compile(r"[\"“]([^\"”]{12,300})[\"”]")
COL_RE = re.compile(r"`([A-Za-z][A-Za-z0-9_]*)`")
NOTRUN_RE = re.compile(r"\b(not run|never run|not yet run|was not run|has not been run|never been run)\b", re.I)

INDEX = {}
for p in REPO.rglob("*"):
    if p.is_file() and not (set(p.parts) & SKIP_DIRS) and p.stat().st_size < 50_000_000:
        INDEX.setdefault(p.name, []).append(p)


def norm(s):
    s = re.sub(r"[*_`>|#]", "", s)
    s = s.replace("’", "'").replace("“", '"').replace("”", '"').replace("—", "-").replace("–", "-")
    return re.sub(r"\s+", " ", s).strip().lower()


def find(name):
    base = name.replace("\\", "/").split("/")[-1]
    if "*" in base or "<" in base:
        return None, "pattern, not a file name"
    hits = INDEX.get(base, [])
    if "/" in name.replace("\\", "/"):
        tail = name.replace("\\", "/")
        hits = [h for h in hits if h.as_posix().endswith(tail)] or hits
    return (hits[0] if hits else None), ("" if hits else "not found in repo")


def text_of(p):
    try:
        return p.read_text(encoding="utf8", errors="replace")
    except Exception:
        return ""


def check_quote(fname, quote):
    p, why = find(fname)
    if not p:
        return "unverifiable", f"{fname}: {why}"
    if p.suffix in (".pdb",):
        return "unverifiable", "binary-like file"
    t = norm(text_of(p))
    q = norm(quote)
    if q in t:
        return "supported", f"found in {p.relative_to(REPO)}"
    words = q.split()
    if len(words) >= 6 and " ".join(words[:6]) in t:
        return "supported", f"opening words found in {p.relative_to(REPO)} (rest paraphrased/truncated)"
    return "CONTRADICTED?", f"quote not found in {p.relative_to(REPO)}"


def header(p):
    with open(p, encoding="utf8", errors="replace") as fh:
        return fh.readline().rstrip("\n").split("\t")


def check_column(fname, col, negated):
    p, why = find(fname)
    if not p or p.suffix != ".tsv":
        return "unverifiable", f"{fname}: {why or 'not a tsv'}"
    h = header(p)
    present = col in h
    if negated:
        return ("supported" if not present else "CONTRADICTED?"), f"`{col}` {'in' if present else 'not in'} header of {p.name}"
    return ("supported" if present else "CONTRADICTED?"), f"`{col}` {'in' if present else 'not in'} header of {p.name}"


def script_outputs(p):
    doc = text_of(p).split('"""')
    doc = doc[1] if len(doc) > 2 else ""
    outs = []
    for m in re.finditer(r"Writes?\s*:?(.*?)(?:\n\s*\n|\nRun|$)", doc, re.S):
        outs += re.findall(r"([A-Za-z0-9_./*<>-]+\.(?:tsv|md|fasta|nwk|txt|json))", m.group(1))
    return outs


def check_run(fname):
    p, why = find(fname)
    if not p:
        return "unverifiable", f"{fname}: {why}"
    outs = script_outputs(p)
    if not outs:
        return "unverifiable", "script docstring names no outputs"
    existing = [o for o in outs if "*" not in o and "<" not in o and find(o)[0]]
    if existing:
        q = find(existing[0])[0]
        return "CONTRADICTED?", f"outputs exist: {', '.join(existing[:4])} (e.g. {q.relative_to(REPO)})"
    return "supported", f"none of its outputs exist ({', '.join(outs[:4])})"


def claims_in(line):
    out = []
    files = FILE_RE.findall(line)
    if not files:
        return out
    for f in files:
        p, why = find(f)
        out.append(("A", f, "", "supported" if p else ("unverifiable" if why.startswith("pattern") else "CONTRADICTED?"),
                    why or f"exists: {p.relative_to(REPO)}"))
    quotes = QUOTE_RE.findall(line)
    for q in quotes:
        if any(k in line.lower() for k in ("says", "said", "reads", "states", "line ", "lines ", "docstring", "quote", ":")):
            for f in files:
                if not f.endswith(".py") and not f.endswith((".md", ".tsv", ".txt")):
                    continue
                v, why = check_quote(f, q)
                out.append(("B", f, q, v, why))
    if re.search(r"\bcolumns?\b", line, re.I):
        neg = bool(re.search(r"has no .{0,40}column|no .{0,30}columns?\b", line, re.I))
        cols = [c for c in COL_RE.findall(line) if not re.search(r"\.\w+$", c) and ("_" in c)]
        for f in files:
            if f.endswith(".tsv"):
                for c in cols:
                    v, why = check_column(f, c, neg)
                    out.append(("C", f, c, v, why))
    if NOTRUN_RE.search(line):
        for f in files:
            if f.endswith(".py"):
                v, why = check_run(f)
                out.append(("D", f, NOTRUN_RE.search(line).group(1), v, why))
    return out


def main():
    controls = [
        (claims_in('`p27_genome_scan.py` docstring says "only sensitive above about 50 %"'), "B", "CONTRADICTED?"),
        (claims_in('`p27_genome_scan.py` docstring says "exact 5-mer matches to the query protein"'), "B", "supported"),
        (claims_in('`p10_all_fusions.tsv` has the column `adometdc_end`'), "C", "CONTRADICTED?"),
        (claims_in('`q3_fusion_gene_models.py` was never run'), "D", "CONTRADICTED?"),
    ]
    ok = True
    lines = []
    for cl, kind, want in controls:
        got = [c for c in cl if c[0] == kind]
        good = bool(got) and got[0][3] == want
        ok &= good
        lines.append(f"{'PASS' if good else 'FAIL'} {kind}: expected {want}, got {got[0][3] if got else 'no claim extracted'} "
                     f"({got[0][4] if got else ''})")
    status = ("PASSED" if ok else "FAILED") + "\n" + "\n".join(lines) + "\n"
    (OUT / "CONTROL_STATUS.txt").write_text(status, encoding="utf8")
    print(status, flush=True)
    if not ok:
        return
    rows = []
    for rep in REPORTS:
        for n, line in enumerate(rep.read_text(encoding="utf8", errors="replace").splitlines(), 1):
            for kind, f, what, v, why in claims_in(line):
                rows.append({"report": rep.relative_to(REPO).as_posix(), "line": n, "type": kind, "file": f,
                             "claim": what, "verdict": v, "evidence": why, "text": line.strip()[:400]})
    with open(OUT / "claims.tsv", "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    from collections import Counter
    print(Counter((r["type"], r["verdict"]) for r in rows), flush=True)
    print(OUT / "claims.tsv", flush=True)


if __name__ == "__main__":
    main()
