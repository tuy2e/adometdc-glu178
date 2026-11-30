#!/usr/bin/env python3
"""p36b: read the 13 human-ODC functional residues off p10's own ODC alignment.

The alignment contains P11926 as a reference row, so human positions map to
alignment columns exactly. This is the right instrument for the fusion-embedded
ODC domains, which are far too degenerate (~20% id) for pairwise alignment to
place sites reliably.
"""
import sys
from Bio import SeqIO

ALN = "/mnt/user-data/uploads/adometdc-glu178/9_dataset_survey/results/p10_odc_alignment.fasta"
# The alignment carries only the ODC domain: human residues 40-387 (offset 39).
# Y389 falls outside it and cannot be read here.
OFFSET = 39
SITES = [69, 197, 200, 237, 274, 275, 276, 277, 331, 332, 360, 361]
LABEL = {69: "K69", 197: "H197", 200: "S200", 237: "G237", 274: "E274",
         275: "P275", 276: "G276", 277: "R277", 331: "Y331", 332: "D332",
         360: "C360", 361: "D361"}
EXPECT = "KHSGEPGRYDCD"

recs = list(SeqIO.parse(ALN, "fasta"))
by_id = {r.id: r for r in recs}
ref = by_id["P11926"]

# map 1-based human position -> alignment column, via the slice offset
pos2col, p = {}, OFFSET
for col, ch in enumerate(str(ref.seq)):
    if ch not in "-.":
        p += 1
        pos2col[p] = col
assert p == 387, f"reference row ends at human {p}, expected 387"

cols = [pos2col[s] for s in SITES]
got = "".join(str(ref.seq)[c] for c in cols)
assert got == EXPECT, f"CONTROL FAILED: {got} != {EXPECT}"
print(f"CONTROL  P11926 self            : {got}  (expected {EXPECT}) OK")
for ctrl, note in [("P07805", "T. brucei ODC, functional"),
                   ("O14977", "human AZIN1, known dead ODC paralog"),
                   ("P00861", "E. coli DAPDC, different family")]:
    s = str(by_id[ctrl].seq)
    print(f"CONTROL  {ctrl} {note:36s}: " + "".join(s[c] for c in cols))
print()


def row(rec):
    s = str(rec.seq)
    return [s[c] if s[c] not in ".-" else "-" for c in cols]


targets = sys.argv[1:]
hdr = ["accession", "organism", "kind", "status"] + [LABEL[x] for x in SITES] + ["K69", "C360"]
print("\t".join(hdr))
for r in recs:
    d = r.description
    if targets and not any(t.lower() in d.lower() for t in targets):
        continue
    parts = d.split("|")
    org = parts[0].split(" ", 1)[1] if " " in parts[0] else ""
    kind = parts[2] if len(parts) > 2 else ("reference" if "reference" in d else "")
    status = parts[3] if len(parts) > 3 else ""
    v = row(r)
    k69 = "KEPT" if v[0] == "K" else f"lost({v[0]})"
    c360 = "KEPT" if v[10] == "C" else f"lost({v[10]})"
    print("\t".join([r.id, org, kind, status] + v + [k69, c360]))
