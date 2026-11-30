#!/usr/bin/env python3
"""
p37 - check the 8.5-8.7 A figure in p13.

The claim: in human ODC (PDB 1D7K) the PLP lysine K69 of one chain sits 8.5-8.7 A
(CA-CA) from the catalytic cysteine C360 of the OTHER chain, so one active site is
built across the dimer interface.

That claim depends on residue 69 and residue 360 in the PDB file actually BEING a
lysine and a cysteine. PDB files often number residues differently from UniProt, and
if there is a shift the distance was measured between the wrong two atoms.

This script does not trust the numbering. It:
  1. prints what residue is actually at 69 and at 360 in each chain
  2. measures the CA-CA distances if they are LYS and CYS
  3. if they are NOT, searches for the real catalytic pair and reports the offset

HOW TO RUN
  1. download the structure:  https://files.rcsb.org/download/1D7K.pdb
     (or go to rcsb.org, search 1D7K, Download Files -> PDB Format)
  2. put it in the same folder as this script
  3. pip install biopython      (if you don't have it)
  4. python p37_check_1d7k.py 1D7K.pdb
"""
import sys
import itertools

try:
    from Bio.PDB import PDBParser
except ImportError:
    sys.exit("Need biopython:  pip install biopython")

PDB = sys.argv[1] if len(sys.argv) > 1 else "1D7K.pdb"
K_SITE, C_SITE = 69, 360
PUBLISHED = (8.5, 8.7)

try:
    struct = PDBParser(QUIET=True).get_structure("x", PDB)
except FileNotFoundError:
    sys.exit(f"Can't find {PDB}. Download it from "
             "https://files.rcsb.org/download/1D7K.pdb and put it next to this script.")

model = next(iter(struct))
chains = {c.id: c for c in model}
print(f"file: {PDB}")
print(f"chains: {', '.join(chains)}\n")


def resi(chain, num):
    """Residue at author number `num` in `chain`, or None."""
    for r in chain:
        if r.id[0] == " " and r.id[1] == num:
            return r
    return None


def ca(r):
    return r["CA"] if r is not None and "CA" in r else None


def dist(a, b):
    return (a - b) if (a is not None and b is not None) else None


# ---------- step 1: what is actually sitting at those numbers ----------
print("STEP 1 - what residue is actually at each position")
print(f"{'chain':>6} {'pos':>5} {'residue':>9}   verdict")
ok = True
for cid, ch in chains.items():
    for pos, want in ((K_SITE, "LYS"), (C_SITE, "CYS")):
        r = resi(ch, pos)
        name = r.get_resname() if r is not None else "MISSING"
        good = (name == want)
        ok &= good
        print(f"{cid:>6} {pos:>5} {name:>9}   {'OK, is ' + want if good else '*** NOT ' + want + ' ***'}")
print()

if not ok:
    print("!! The numbering does NOT line up. The 8.5-8.7 A figure may have been")
    print("!! measured between the wrong atoms. Looking for the real pair...\n")
    print("STEP 1b - every LYS/CYS whose CA-CA distance across chains is 6-11 A")
    ids = list(chains)
    found = False
    for a, b in itertools.permutations(ids, 2):
        for r1 in chains[a]:
            if r1.get_resname() != "LYS":
                continue
            for r2 in chains[b]:
                if r2.get_resname() != "CYS":
                    continue
                d = dist(ca(r1), ca(r2))
                if d is not None and 6.0 <= d <= 11.0:
                    found = True
                    print(f"   LYS {r1.id[1]} (chain {a})  ..  CYS {r2.id[1]} (chain {b})"
                          f"   {d:.2f} A   offset vs 69/360: "
                          f"{r1.id[1]-K_SITE:+d} / {r2.id[1]-C_SITE:+d}")
    if not found:
        print("   none found in that range - something is more wrong than an offset")
    print()

# ---------- step 2: the distances ----------
print("STEP 2 - CA-CA distances")
print(f"{'LYS chain':>10} {'CYS chain':>10} {'distance':>10}   kind")
vals = []
for a, b in itertools.product(chains, repeat=2):
    rk, rc = resi(chains[a], K_SITE), resi(chains[b], C_SITE)
    if rk is None or rc is None:
        continue
    d = dist(ca(rk), ca(rc))
    if d is None:
        continue
    kind = "SAME chain (should be far)" if a == b else "ACROSS chains (the claim)"
    vals.append((a, b, d, a != b))
    print(f"{a:>10} {b:>10} {d:>9.2f}A   {kind}")
print()

# ---------- step 3: verdict ----------
print("STEP 3 - verdict")
cross = [d for _, _, d, x in vals if x]
same = [d for _, _, d, x in vals if not x]
if not cross:
    print("  No cross-chain pair could be measured - is 1D7K a dimer in this file?")
else:
    lo, hi = min(cross), max(cross)
    print(f"  across chains: {lo:.2f} - {hi:.2f} A   (p13 published {PUBLISHED[0]}-{PUBLISHED[1]} A)")
    if same:
        print(f"  same chain:    {min(same):.2f} - {max(same):.2f} A")
    agree = all(PUBLISHED[0] - 0.3 <= d <= PUBLISHED[1] + 0.3 for d in cross)
    if ok and agree:
        print("\n  PASS - right residues, distance reproduces p13.")
    elif ok:
        print("\n  residues are right, but the distance does NOT match p13.")
        print("  Check whether p13 used a different structure or different atoms.")
    else:
        print("\n  FAIL - the residues at 69/360 are not LYS/CYS. See step 1b above.")
    if same and cross and min(same) < max(cross):
        print("\n  NOTE: the same-chain distance is not larger than the cross-chain one.")
        print("  The 'site is built across the interface' story expects it to be.")
