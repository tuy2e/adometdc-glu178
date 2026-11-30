"""p38 item B: control sweep of the ODC site-calling pipelines (13 human-ODC positions).

Pipelines, used unchanged (imported, not edited):
  STRUCT  p7_fusion_validation.structural (TM-align of the human ODC P11926 AF model, residues 1-422, onto the
          candidate model; residue aligned to each site + CA offset) followed by the pLDDT/offset gate
          (p10_red_algal_pattern.gate == p9_self_processing's ODC gate). This is what the ODC_* columns of
          results/p10_all_fusions.tsv hold ("our 23" via p7_partner_integrity.tsv + p9_odc_sites_gated.tsv; "new"
          rows via p10.odc_structural).
  SEQ10   p10_red_algal_pattern.nearest + site_string (local BLOSUM62 11/1 alignment to P11926; also the nearest
          reference = classification). This is p10_all_fusions.tsv's sequence_sites column and the class column of
          p10_species_enzymes.tsv.
  SEQ17   p17_standalone_odc.main (local BLOSUM62 11/1 alignment to P11926), run with its PROTEINS list replaced by
          the controls and its output directory redirected.

CONTROLS FIRST (queue table): P11926 human ODC -> 13/13 K H S G E P G R Y D C D Y; P07805 T. brucei ODC -> 13/13;
P00861 E. coli DAPDC -> classified DAPDC (not ODC); O14977 human AZIN1 -> ODC-fold, known non-functional.
Pass criteria (fixed before the run):
  P11926 and P07805: 13/13 identical residues in every pipeline (STRUCT: 13 'kept').
  P00861: SEQ10 nearest reference is a DAPDC/LysA, tested leave-one-out (its own entry removed from the reference
          set, because with it present the nearest is trivially itself).
  O14977: SEQ10 nearest (leave-one-out) is an antizyme inhibitor, AND not 13/13 in STRUCT (non-functional).
If a pipeline fails a control, its full-table re-run is not reported.

Then the committed tables are rebuilt into data/p38b/ and diffed:
  p17_standalone_odc.tsv (SEQ17, original PROTEINS); p10_all_fusions.tsv ODC_* and sequence_sites (STRUCT/SEQ10).
Run:  py -3.12 p38b_site_call_controls.py
"""
import csv
import json
import sys
import types
from pathlib import Path

# tmtools' compiled DLL is blocked on this machine ("An Application Control policy has blocked this file"), so the
# STRUCT pipeline (TM-align) cannot run here. The sequence pipelines do not call TM-align; tmtools is replaced by a
# stub that RAISES if anything calls it, so no structural number can be produced silently.
try:
    import tmtools  # noqa: F401
    STRUCT_AVAILABLE = True
except ImportError as _e:
    STRUCT_AVAILABLE = False
    STRUCT_ERROR = str(_e)
    _stub = types.ModuleType("tmtools")

    def _blocked(*a, **k):
        raise RuntimeError("tmtools blocked on this machine - structural pipeline not run")
    _stub.tm_align = _blocked
    sys.modules["tmtools"] = _stub

from foldtrace.io import load_structure

import p10_red_algal_pattern as p10
import p17_standalone_odc as p17
import p7_fusion_validation as p7
from p3_residue_grid import PLDDT_OK, RUN, plddt_by_resnum
from p9_self_processing import ODC_SITE_LABELS

sys.stdout.reconfigure(encoding="utf8")
ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "p38b"
OUT.mkdir(parents=True, exist_ok=True)
REFDIR = ROOT / "data" / "references"
CONTROLS = ["P11926", "P07805", "P00861", "O14977"]
HUMAN = "".join(l[0] for l in ODC_SITE_LABELS)        # K H S G E P G R Y D C D Y


def read(path):
    with open(path, encoding="utf8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", encoding="utf8", newline="") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(path, flush=True)


def struct_calls(odc, path, lo, hi=10 ** 6):
    o = p10.odc_structural(odc, path, lo, hi)
    return o, "".join((v["aa"] if v["aa"] not in ("", None) else "-") for v in o["sites"].values()), \
        sum(v["state"] == "kept" for v in o["sites"].values())


def main():
    refs = p10.references()
    odc = p7.sub_structure(load_structure(str(p7.af_model("P11926"))), 1, p7.ODC_ORDERED) if STRUCT_AVAILABLE else None
    labels = {**p10.p6.REFS, **p10.EXTRA_REFS}
    seqs = {a: refs[a] for a in CONTROLS}

    # ---------------- controls
    crow = []
    # SEQ17 with controls
    p17.PROTEINS = [("control", a) for a in CONTROLS]
    p17.OUT = OUT / "p17_controls_cache"
    p17.OUT.mkdir(exist_ok=True)
    p17.RESULTS = OUT / "p17_controls"
    p17.RESULTS.mkdir(exist_ok=True)
    p17.main()
    s17 = {}
    for r in read(p17.RESULTS / "p17_standalone_odc.tsv"):
        s17.setdefault(r["accession"], {})[r["site"]] = r["aligned_aa"]
    for a in CONTROLS:
        seq = seqs[a]
        if STRUCT_AVAILABLE:
            o, st_aa, st_kept = struct_calls(odc, REFDIR / f"AF-{a}.pdb", 1)
        else:
            o, st_aa, st_kept = {"tm": float("nan"), "sites": {}}, "not tested", ""
        best, other, odc_res = p10.nearest(seq, refs)
        sq10 = "".join(odc_res.get(int(l[1:]), "-") for l in ODC_SITE_LABELS)
        # leave-one-out nearest: drop the control itself from the label set
        if a in ("P00861", "O14977"):       # classification controls; P11926 must stay (nearest() reads sites from it)
            saved = dict(p10.p6.REFS), dict(p10.EXTRA_REFS)
            p10.p6.REFS.pop(a, None)
            p10.EXTRA_REFS.pop(a, None)
            loo, loo_other, _ = p10.nearest(seq, refs)
            p10.p6.REFS.clear(); p10.p6.REFS.update(saved[0])
            p10.EXTRA_REFS.clear(); p10.EXTRA_REFS.update(saved[1])
        else:
            loo = {"label": "(not applicable)"}
        sq17 = "".join(s17[a].get(l, "-") for l in ODC_SITE_LABELS)
        crow.append({"control": a, "expected": {"P11926": f"13/13 {HUMAN}", "P07805": f"13/13 {HUMAN}",
                                                "P00861": "classified DAPDC", "O14977": "ODC-fold, non-functional"}[a],
                     "STRUCT_residues": st_aa, "STRUCT_kept": st_kept, "STRUCT_TM": round(o["tm"], 3),
                     "STRUCT_states": " ".join(f"{l}:{v['aa']}{'' if v['state'] == 'kept' else '(' + v['state'] + ('/' + v['why'] if v['why'] else '') + ')'}"
                                               for l, v in o["sites"].items()),
                     "SEQ10_residues": sq10, "SEQ10_identical": sum(x == y for x, y in zip(sq10, HUMAN)),
                     "SEQ10_nearest": best["label"], "SEQ10_nearest_leave_one_out": loo["label"],
                     "SEQ17_residues": sq17, "SEQ17_identical": sum(x == y for x, y in zip(sq17, HUMAN))})
        print(crow[-1], flush=True)
    # verdicts
    c = {r["control"]: r for r in crow}
    verdict = {}
    for pipe, key, kept in (("STRUCT", "STRUCT_residues", "STRUCT_kept"), ("SEQ10", "SEQ10_residues", "SEQ10_identical"),
                            ("SEQ17", "SEQ17_residues", "SEQ17_identical")):
        if pipe == "STRUCT" and not STRUCT_AVAILABLE:
            verdict[pipe] = None
            continue
        ok = all(c[a][key] == HUMAN and c[a][kept] == 13 for a in ("P11926", "P07805"))
        verdict[pipe] = ok
    lab = lambda s: s.split()[0]
    verdict["SEQ10_class_DAPDC"] = lab(c["P00861"]["SEQ10_nearest_leave_one_out"]).startswith(("DAPDC", "LysA"))
    verdict["SEQ10_class_AZIN"] = lab(c["O14977"]["SEQ10_nearest_leave_one_out"]).startswith("AZIN")
    verdict["STRUCT_AZIN_not_13"] = (c["O14977"]["STRUCT_kept"] < 13) if STRUCT_AVAILABLE else None
    write(OUT / "controls.tsv", crow)
    (OUT / "CONTROL_STATUS.txt").write_text("\n".join(
        f"{k}: " + ("NOT TESTED (tmtools blocked by Application Control policy)" if v is None else
                    "PASSED" if v else "FAILED") for k, v in verdict.items()) + "\n", encoding="utf8")
    print(verdict, flush=True)

    # ---------------- full re-runs + diff
    diffs = []
    import importlib
    importlib.reload(p17)                       # restores the original PROTEINS list
    if verdict["SEQ17"]:
        p17.RESULTS = OUT / "p17_rerun"
        p17.RESULTS.mkdir(exist_ok=True)
        p17.main()                              # OUT left at data/p17_standalone (same cached JSON as the committed run)
        new = {(r["accession"], r["site"]): r for r in read(p17.RESULTS / "p17_standalone_odc.tsv")}
        old = {(r["accession"], r["site"]): r for r in read(ROOT / "results" / "p17_standalone_odc.tsv")}
        for k in sorted(set(new) | set(old)):
            a, b = old.get(k), new.get(k)
            if a != b:
                diffs.append({"table": "p17_standalone_odc.tsv", "key": f"{k[0]} {k[1]}",
                              "committed": json.dumps(a) if a else "(missing)", "rerun": json.dumps(b) if b else "(missing)"})
        print(f"p17 rows committed {len(old)}, rerun {len(new)}, differing {sum(d['table'].startswith('p17') for d in diffs)}",
              flush=True)

    committed = read(ROOT / "results" / "p10_all_fusions.tsv")
    integ = {r["accession"]: r for r in read(ROOT / "results" / "p7_partner_integrity.tsv")}
    search = {}
    for r in read(ROOT / "results" / "p10_fusion_search.tsv"):
        for a in [r["upi"]] + [x for x in r["uniprot_accessions"].split(",") if x]:
            search[a] = r
            search.setdefault(a.split(".")[0], r)     # p10.af_model strips ".version"
    cache = json.loads(next((ROOT / "data" / "p10").glob("uniparc__feature_id_PF01536_*.json")).read_text(encoding="utf8"))
    useq = {e["uniParcId"]: e["sequence"]["value"] for e in cache}
    rebuilt = []
    n_cmp = 0
    for f in committed:
        a = f["accession"]
        row = {"accession": a, "set": f["set"]}
        if f["set"] == "our 23" and verdict["STRUCT"]:
            path = RUN / "models" / f"{a}.pdb"
            lo = int(integ[a]["partner_from"])
            tm, n_al, sites, maxgap = p7.structural(odc, path, lo, 10 ** 6)
            pl = plddt_by_resnum(path)
            for l in ODC_SITE_LABELS:
                aa, rn, off = sites[int(l[1:])]
                p = pl.get(rn) if rn != "" else None
                st, why = p10.gate(aa if aa != "-" else None, l[0], off, p)
                row[f"ODC_{l}"] = f"{aa if aa != '-' else ''} {st}"
        elif f["set"] == "new" and f["model"] == "AlphaFold DB" and verdict["STRUCT"]:
            s = search.get(a)
            if s is None:
                row["note"] = "not found in p10_fusion_search.tsv"
            else:
                seq = useq[s["upi"]]
                path = p10.MODELS / f"AF-{a}.pdb"
                lo = int(s["plp_start"])
                hi = 10 ** 6 if s["adometdc_then_plp"] == "True" else int(s["plp_end"]) + 25
                o = p10.odc_structural(odc, path, max(1, lo - 25), hi)
                for l, v in o["sites"].items():
                    row[f"ODC_{l}"] = f"{v['aa']} {v['state']}"
                q = seq[(int(s["adometdc_end"]) if s["adometdc_end"] else lo - 1):] if s["adometdc_then_plp"] == "True" \
                    else seq[lo - 1:int(s["plp_end"])]
                if verdict["SEQ10"]:
                    row["sequence_sites"] = p10.site_string(p10.nearest(q, refs)[2])
        elif f["set"] == "new" and verdict["SEQ10"]:
            s = search.get(a)
            if s is not None:
                seq = useq[s["upi"]]
                lo = int(s["plp_start"])
                q = seq[(int(s["adometdc_end"]) if s["adometdc_end"] else lo - 1):] if s["adometdc_then_plp"] == "True" \
                    else seq[lo - 1:int(s["plp_end"])]
                row["sequence_sites"] = p10.site_string(p10.nearest(q, refs)[2])
        rebuilt.append(row)
        for k, v in row.items():
            if k.startswith("ODC_") or k == "sequence_sites":
                n_cmp += 1
                if (f.get(k) or "").strip() != v.strip():
                    diffs.append({"table": "p10_all_fusions.tsv", "key": f"{a} {k}", "committed": f.get(k, ""), "rerun": v})
    write(OUT / "p10_all_fusions_sites_rebuilt.tsv", rebuilt)
    print(f"p10 cells compared {n_cmp}, differing {sum(d['table'].startswith('p10') for d in diffs)}", flush=True)
    write(OUT / "diff.tsv", diffs or [{"table": "-", "key": "-", "committed": "no differences", "rerun": ""}])


if __name__ == "__main__":
    main()
