"""p26: the four figures (distribution, domain architecture, ODC tree, site heatmap).

Every number drawn is computed here from a results/ or data/ file; nothing is typed in by hand except the
Michael 2017 statement (two genera named), which comes from 5_literature/novelty_reading_list.md (line 71:
"Class-2 AdoMetDC is fused to ODC in *Plasmodium* and in the green alga *Micromonas* (Green 2011)").

Inputs
  Fig 1  results/p10_fusion_search.tsv (311 rows), data/p21/genera.json (UniProt genus ranks, p21d)
  Fig 2  results/p10_fusion_search.tsv (Pfam coordinates), results/p7_linkers.tsv (structure-defined linkers,
         our 23), results/fusion_architectures.tsv (checked: it has no bacterial PLP-first fusion row and no
         per-domain coordinates, so it cannot supply spans)
  Fig 3  results/p21c_tree.treefile (IQ-TREE ML tree, UFBoot on nodes), results/p21c_sets.tsv (tip labels)
  Fig 4  results/p9_odc_sites_gated.tsv (per-site states), results/p21b_core_sites.tsv (core list),
         results/p21b_rescore.tsv (per-protein call under the core list), results/p10_all_fusions.tsv (lineage)

Writes figures/fig1_distribution.{png,pdf}, fig2_architecture.{png,pdf}, fig3_odc_tree.{png,pdf},
fig4_site_heatmap.{png,pdf} and results/p26_numbers.tsv (every number shown, with its source).
Run:  py -3.12 p26_figures.py
"""
import csv
import json
import re
import statistics as st
import sys
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, FancyBboxPatch
from Bio import Phylo

sys.stdout.reconfigure(encoding="utf8")
ROOT = Path(__file__).resolve().parent.parent
RES, DATA, FIG = ROOT / "results", ROOT / "data", ROOT / "figures"
FIG.mkdir(exist_ok=True)

# Okabe-Ito (colourblind-safe); every colour-coded item is also labelled or patterned for greyscale.
OI = {"black": "#000000", "orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73", "yellow": "#F0E442",
      "blue": "#0072B2", "verm": "#D55E00", "purple": "#CC79A7", "grey": "#999999"}
plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "font.size": 7, "axes.titlesize": 8, "axes.labelsize": 7,
                     "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6})
COL_W = 3.5   # inches, one journal column (89 mm)
NUMBERS = []  # (figure, quantity, value, source)


def note(fig, what, value, source):
    NUMBERS.append((fig, what, value, source))


def read(path):
    with open(path, encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(fig, name):
    for ext in ("png", "pdf"):
        p = FIG / f"{name}.{ext}"
        fig.savefig(p, dpi=300, bbox_inches="tight")
        print(p)
    plt.close(fig)


SEARCH = read(RES / "p10_fusion_search.tsv")
DROP = {r["upi"] for r in SEARCH if r["group"] == "Metazoa"}   # Piliocolobus row: parasite-derived (p21d)
assert len(DROP) == 1


TAX = json.loads((DATA / "p21" / "taxonomy_ranks.json").read_text(encoding="utf8"))


def lineage_row(r):
    # the lineage column of p10_fusion_search.tsv is truncated for some rows, so use the full UniProt lineage (p21d)
    g, L = r["group"], {n for n, _ in TAX[r["taxid"]]["lineage"]}
    if g == "Alveolata":
        if "Haemosporida" in L:
            return "Alveolata: haemosporidians"
        if "Dinophyceae" in L:
            return "Alveolata: dinoflagellates"
        return "Alveolata: other"
    if g == "Viridiplantae":
        for k in ("Streptophyta", "Chlorophyta", "Prasinodermophyta"):
            if k in L:
                return f"Viridiplantae: {k}"
    if g == "other" and "CRuMs" in L:
        return "CRuMs"
    if g == "Glaucocystophyceae":
        return "Glaucophyta"
    return g


# ---------------------------------------------------------------------------------------------- Fig 1
def fig1():
    genus_of = {t: g for g, ts in json.loads((DATA / "p21" / "genera.json").read_text(encoding="utf8")).items()
                for t in ts}
    euk = [r for r in SEARCH if r["group"] != "Bacteria" and r["upi"] not in DROP]
    bac = [r for r in SEARCH if r["group"] == "Bacteria"]
    rows = defaultdict(list)
    for r in euk:
        rows[lineage_row(r)].append(r)
    order = sorted(rows, key=lambda k: -len(rows[k]))
    n_org = len({r["taxid"] for r in euk})
    n_gen = len({genus_of[r["taxid"]] for r in euk if r["taxid"] in genus_of})
    note(1, "eukaryotic sequences (Piliocolobus row dropped)", len(euk), "p10_fusion_search.tsv")
    note(1, "eukaryotic organisms (taxids)", n_org, "p10_fusion_search.tsv")
    note(1, "eukaryotic genera (UniProt rank genus)", n_gen, "data/p21/genera.json")
    note(1, "bacterial sequences", len(bac), "p10_fusion_search.tsv")
    note(1, "bacterial organisms (taxids)", len({r["taxid"] for r in bac}), "p10_fusion_search.tsv")
    # genera named in Michael 2017 (via novelty_reading_list.md line 71)
    named = {"Plasmodium": "Alveolata: haemosporidians", "Micromonas": "Viridiplantae: Chlorophyta"}
    for g, row in named.items():
        assert any(genus_of.get(r["taxid"]) == g for r in rows[row]), g

    bgen = Counter(genus_of.get(r["taxid"], "no genus rank") for r in bac)
    border = sorted(bgen, key=lambda k: (k == "no genus rank", -bgen[k]))
    plp_first = {genus_of.get(r["taxid"], "no genus rank"): 0 for r in bac}
    for r in bac:
        if r["adometdc_then_plp"] == "False":
            plp_first[genus_of.get(r["taxid"], "no genus rank")] += 1
    note(1, "bacterial sequences PLP domain first", sum(plp_first.values()), "p10_fusion_search.tsv")

    fig, (a, b) = plt.subplots(2, 1, figsize=(COL_W, 5.6), gridspec_kw={"height_ratios": [len(order) + 2.5, len(border) + 1.5]})
    y = range(len(order))[::-1]
    seqs = [len(rows[k]) for k in order]
    orgs = [len({r["taxid"] for r in rows[k]}) for k in order]
    h = 0.38
    a.barh([v + h / 2 for v in y], seqs, h, color=OI["blue"], label="sequences", edgecolor="white", linewidth=0.4)
    a.barh([v - h / 2 for v in y], orgs, h, color="white", edgecolor=OI["blue"], hatch="////", linewidth=0.6,
           label="organisms (taxids)")
    for yy, s, o, k in zip(y, seqs, orgs, order):
        a.text(s + 1.5, yy + h / 2, str(s), va="center", fontsize=6)
        a.text(o + 1.5, yy - h / 2, str(o), va="center", fontsize=6, color="#444444")
        note(1, f"{k}: sequences / organisms", f"{s} / {o}", "p10_fusion_search.tsv")
    labels = []
    for k in order:
        star = " ★" if k in named.values() else ""
        labels.append(k + star)
    a.set_yticks(list(y), labels)
    a.set_xlim(0, max(seqs) * 1.18)
    a.set_xlabel("count")
    a.spines[["top", "right"]].set_visible(False)
    a.set_title(f"A  Eukaryotic fusions (AdoMetDC first)\n    {len(euk)} sequences, {n_org} organisms, {n_gen} genera",
                loc="left", fontsize=7, fontweight="bold")
    a.legend(loc="lower right", frameon=False)
    a.text(0.98, 0.42, "★ genus named in Michael 2017\n(Plasmodium; Micromonas):\n2 genera in the literature,\n"
           f"{n_gen} eukaryotic genera here", transform=a.transAxes, ha="right", va="center", fontsize=6.5,
           bbox=dict(boxstyle="round,pad=0.35", fc="#F2F2F2", ec="#666666", lw=0.5))

    yb = range(len(border))[::-1]
    bs = [bgen[k] for k in border]
    b.barh(list(yb), bs, 0.6, color=OI["orange"], edgecolor="black", linewidth=0.4)
    for yy, k, s in zip(yb, border, bs):
        extra = "" if plp_first[k] == s else f"  ({s - plp_first[k]} not PLP-first)"
        b.text(s + 0.5, yy, f"{s}{extra}", va="center", fontsize=6)
        note(1, f"bacteria {k}: sequences (PLP-first)", f"{s} ({plp_first[k]})", "p10_fusion_search.tsv + genera.json")
    b.set_yticks(list(yb), [k if k == "no genus rank" else k for k in border], fontstyle="normal")
    for t in b.get_yticklabels():
        if t.get_text() != "no genus rank":
            t.set_fontstyle("italic")
    b.set_xlim(0, max(bs) * 1.35)
    b.set_xlabel("sequences")
    b.spines[["top", "right"]].set_visible(False)
    b.set_title(f"B  Bacterial fusions (a separate type, mostly PLP first)\n    {len(bac)} sequences, "
                f"{len({r['taxid'] for r in bac})} organisms", loc="left", fontsize=7, fontweight="bold")
    fig.tight_layout(h_pad=1.2)
    save(fig, "fig1_distribution")


# ---------------------------------------------------------------------------------------------- Fig 2
def doms(a):
    return [(m[0], int(m[1]), int(m[2])) for m in re.findall(r"(PF\d+) (\d+)-(\d+)", a)]


def spans(rows, first_ids, plp_ids):
    out = []
    for r in rows:
        d = doms(r["pfam_architecture"])
        a = [x for x in d if x[0] in first_ids]
        p = [x for x in d if x[0] in plp_ids]
        out.append((min(x[1] for x in a), max(x[2] for x in a), min(x[1] for x in p), max(x[2] for x in p),
                    int(r["length"])))
    return out


def fig2():
    euk = [r for r in SEARCH if r["group"] != "Bacteria" and r["upi"] not in DROP]
    bac = [r for r in SEARCH if r["group"] == "Bacteria" and r["adometdc_then_plp"] == "False"]
    E = spans(euk, {"PF01536"}, {"PF02784", "PF00278"})
    B = spans(bac, {"PF02675"}, {"PF02784", "PF00278"})
    assert all(x[1] < x[2] for x in E) and all(x[3] < x[0] for x in B)
    med = lambda xs, i: st.median(x[i] for x in xs)
    e = {k: med(E, i) for i, k in enumerate(["a1", "a2", "p1", "p2", "L"])}
    b = {k: med(B, i) for i, k in enumerate(["a1", "a2", "p1", "p2", "L"])}
    e_link = st.median(x[2] - x[1] - 1 for x in E)
    b_link = st.median(x[0] - x[3] - 1 for x in B)
    p7 = [r for r in read(RES / "p7_linkers.tsv") if "reference" not in r["accession"]]
    p7_link = st.median(int(r["linker_len"]) for r in p7)
    fa = read(RES / "fusion_architectures.tsv")
    assert not any(r["arch_pfam_ids"].startswith("PF02784") and "PF02675" in r["arch_pfam_ids"] for r in fa)
    for k, v in e.items():
        note(2, f"eukaryotic median {k} (n={len(E)})", v, "p10_fusion_search.tsv Pfam coordinates")
    for k, v in b.items():
        note(2, f"bacterial PLP-first median {k} (n={len(B)})", v, "p10_fusion_search.tsv Pfam coordinates")
    note(2, "eukaryotic median Pfam linker", e_link, "p10_fusion_search.tsv")
    note(2, "bacterial median Pfam linker", b_link, "p10_fusion_search.tsv")
    note(2, "our 23: median structure-defined linker", p7_link, "p7_linkers.tsv")
    hae = [x for x, r in zip(E, euk) if lineage_row(r) != "Alveolata: haemosporidians"]
    note(2, f"eukaryotic median Pfam linker without haemosporidians (n={len(hae)})",
         st.median(x[2] - x[1] - 1 for x in hae), "p10_fusion_search.tsv")
    note(2, f"eukaryotic median length without haemosporidians (n={len(hae)})", st.median(x[4] for x in hae),
         "p10_fusion_search.tsv")

    fig, ax = plt.subplots(figsize=(COL_W, 2.3))
    H = 0.5
    R = lambda v: int(v + 0.5)   # medians of an even count can end in .5; shown rounded half up
    def box(x0, x1, y, fc, hatch, name, tc="black"):
        ax.add_patch(Rectangle((x0, y - H / 2), x1 - x0, H, fc=fc, ec="black", lw=0.6, hatch=hatch))
        ax.text((x0 + x1) / 2, y, name, ha="center", va="center", fontsize=6.2, color=tc,
                bbox=dict(fc="white", ec="none", pad=0.5) if hatch else None)
        ax.text(x0, y - H / 2 - 0.04, str(R(x0)), ha="center", va="top", fontsize=5.6)
        ax.text(x1, y - H / 2 - 0.04, str(R(x1)), ha="center", va="top", fontsize=5.6)
    def chain(y, L):
        ax.plot([1, L], [y, y], color="black", lw=1.0, zorder=0, solid_capstyle="butt")
        ax.text(L + 12, y, f"{R(L)} aa", va="center", fontsize=6)
    def linker(x0, x1, y, text):
        ax.annotate("", (x0, y + H / 2 + 0.1), (x1, y + H / 2 + 0.1),
                    arrowprops=dict(arrowstyle="<->", lw=0.6, shrinkA=0, shrinkB=0))
        ax.text((x0 + x1) / 2, y + H / 2 + 0.15, text, ha="center", va="bottom", fontsize=5.8)
    ye, yb = 1.75, 0.45
    chain(ye, e["L"])
    box(e["a1"], e["a2"], ye, OI["blue"], None, "AdoMetDC, class 2\n(PF01536)", "white")
    box(e["p1"], e["p2"], ye, OI["orange"], None, "PLP decarboxylase\n(PF02784/PF00278)")
    linker(e["a2"], e["p1"], ye, f"linker {R(e_link)}\n(our 23 by structure: {R(p7_link)})")
    chain(yb, b["L"])
    box(b["p1"], b["p2"], yb, OI["orange"], None, "PLP\ndecarboxylase\n(PF02784)")
    box(b["a1"], b["a2"], yb, OI["sky"], "////", "")
    ax.text((b["a1"] + b["a2"]) / 2, yb - H / 2 - 0.2, "AdoMetDC, prokaryotic\n(PF02675)", ha="center",
            va="top", fontsize=6.2)
    linker(b["p2"], b["a1"], yb, f"linker {R(b_link)}")
    ax.set_yticks([ye, yb], [f"Eukaryotic\n(n = {len(E)})", f"Bacterial\nPLP-first\n(n = {len(B)})"])
    ax.tick_params(axis="y", length=0)
    # scale bar instead of an x axis
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks([])
    sb0 = 1
    ax.plot([sb0, sb0 + 100], [-0.25, -0.25], color="black", lw=1.2, solid_capstyle="butt")
    ax.text(sb0 + 50, -0.32, "100 residues", ha="center", va="top", fontsize=6)
    ax.text(e["L"] + 60, -0.25, "N → C; boxes = median Pfam\nboundaries, drawn to scale", ha="right",
            va="top", fontsize=5.6, color="#444444")
    ax.set_xlim(-5, e["L"] + 70)
    ax.set_ylim(-0.55, 2.45)
    fig.tight_layout()
    save(fig, "fig2_architecture")


# ---------------------------------------------------------------------------------------------- Fig 3
RED_BG = "A0A1X6PGY4 A0A2V3IZY9 A0ACC3CDY0 UPI003E63B0D5 UPI00403B59D6".split()   # Bangiales + Gracilariales
RED_GALD = "A0A9C7PQ51 A0A9C7PSW2 A0AAV9I966 M2YAF1 UPI00207E5336".split()
RHODO, FRAG, PERC, HERIB = "A0AAV8UZF7", "UPI0017429AE9", "A0A7S1KLJ4", "UPI0034ACD96C"
GROUP_COL = {"Rhodophyta": OI["verm"], "Viridiplantae": OI["green"], "Alveolata": OI["blue"],
             "Bacteria": OI["orange"], "Heterolobosea": OI["purple"], "Stramenopiles": OI["sky"]}


def fig3():
    tree = Phylo.read(RES / "p21c_tree.treefile", "newick")
    sets = {r["id"]: r for r in read(RES / "p21c_sets.tsv")}
    srch = {}
    for r in SEARCH:
        for k in [r["upi"]] + [a.split(".")[0] for a in r["uniprot_accessions"].split(",") if a]:
            srch[k] = r
    n_all = len(tree.get_terminals())
    note(3, "tips in p21c tree", n_all, "p21c_tree.treefile")
    pili = [t.name for t in tree.get_terminals() if sets[t.name]["group"] == "Metazoa"]
    for p in pili:
        tree.prune(p)
    tree.root_at_midpoint()
    red = RED_BG + RED_GALD + [RHODO]
    keep = set(red + [FRAG, PERC, HERIB])

    def mrca(ids):
        return tree.common_ancestor(ids)
    n_red = mrca(red)
    assert len(n_red.get_terminals()) == 12 and n_red.confidence == 98
    n_bg, n_ga = mrca(RED_BG), mrca(RED_GALD)
    assert len(n_bg.get_terminals()) == 5 and n_bg.confidence == 100
    assert len(n_ga.get_terminals()) == 5 and n_ga.confidence == 100
    n_pair = mrca([RHODO, FRAG])
    assert len(n_pair.get_terminals()) == 2
    n_ph = mrca([PERC, HERIB])
    assert len(n_ph.get_terminals()) == 2
    n_rp = mrca(red + [PERC])
    green = [k for k, r in sets.items() if r["in_tree"] == "True" and r["kind"] == "fusion" and r["group"] == "Viridiplantae"]
    n_green = mrca(green)
    green_out = [t.name for t in n_green.get_terminals() if t.name not in green]
    for n, what in [(n_red, "red-algal fusion clade (12 tips incl. UPI0017429AE9)"),
                    (n_bg, "Bangiales + Gracilariales fusions (5)"), (n_ga, "Galdieria fusions (5)"),
                    (n_pair, "Rhodosorus fusion + UPI0017429AE9"), (n_ph, "Percolomonas + Heribaudiella"),
                    (n_rp, f"smallest clade with red algae + Percolomonas ({len(n_rp.get_terminals())} tips)"),
                    (n_green, f"smallest clade with all {len(green)} green fusions ({len(n_green.get_terminals())} tips)")]:
        note(3, f"UFBoot: {what}", n.confidence, "p21c_tree.treefile")

    def cat(name):
        r = sets[name]
        if r["kind"] == "reference":
            return "ref:" + name
        if r["kind"] == "standalone":
            return "standalone PLP decarboxylases"
        if r["group"] == "Bacteria":
            return "bacterial fusions"
        s = srch.get(name)
        return lineage_row(s) + " fusions" if s else r["group"] + " fusions"

    KEEP_REFS = {"P11926", "P07805", "P08432", "O50657"}   # human, T. brucei, yeast ODC; Selenomonas LDC/ODC
    def ccat(name):   # coarser category used for collapsing
        r = sets[name]
        if r["kind"] == "fusion":
            return "fusion:" + r["group"]
        return "keep:" + name if name in KEEP_REFS else "non-fusion"
    leaves = []   # (kind, label, n, colour, clade)

    def collapsed_label(tips):
        c = ccat(tips[0])
        if c == "non-fusion":
            k = Counter(sets[t]["kind"] for t in tips)
            return " + ".join(f"{v} {'reference' if q == 'reference' else 'standalone'}" for q, v in sorted(k.items()))                 + " decarboxylases"
        g = sets[tips[0]]["group"]
        if g == "Bacteria":
            return f"bacterial fusions ({len(tips)})"
        sub = Counter(lineage_row(srch[t]).split(": ")[-1] for t in tips)
        if g == "other":
            return f"{next(iter(sub))} fusions ({len(tips)})"
        if len(sub) == 1:
            return f"{g} fusions, {next(iter(sub))} ({len(tips)})"
        return f"{g} fusions ({len(tips)}: " + ", ".join(f"{v} {q}" for q, v in sub.most_common()) + ")"

    def walk(cl):
        if cl is n_green:
            leaves.append(("C", f"Green-lineage fusions ({len(green)}) + {len(green_out)} others*",
                           len(n_green.get_terminals()), OI["green"], cl))
            return
        tips = [t.name for t in cl.get_terminals()]
        if not keep & set(tips):
            cs = {ccat(t) for t in tips}
            if len(cs) == 1 and len(tips) > 1:
                leaves.append(("C", collapsed_label(tips), len(tips), colour(tips[0]), cl))
                return
        if cl.is_terminal():
            leaves.append(("T", tip_label(cl.name), 1, colour(cl.name), cl))
            return
        for ch in cl.clades:
            walk(ch)

    def colour(name):
        r = sets[name]
        if r["kind"] != "fusion":
            return "#BBBBBB"
        return GROUP_COL.get(r["group"], OI["grey"])

    def tip_label(name):
        r = sets[name]
        if name == FRAG:
            return f"{name} (Rhodosorus; fusion-derived†)"
        if r["kind"] == "reference":
            return r["organism"]
        if r["kind"] == "standalone":
            return f"{r['organism']} standalone"
        org = r["organism"]
        if name in keep:
            return f"{org} {name}"
        return f"{org} fusion" if r["group"] != "Metazoa" else org

    walk(tree.root)
    note(3, "rows drawn after collapsing", len(leaves), "p21c_tree.treefile")
    note(3, "tips represented", sum(l[2] for l in leaves), "p21c_tree.treefile")
    note(3, "collapsed groups", sum(l[0] == "C" for l in leaves), "p21c_tree.treefile")

    # layout
    depth = tree.depths()
    ypos = {}
    for i, l in enumerate(leaves):
        ypos[id(l[4])] = len(leaves) - 1 - i
    def y_of(cl):
        if id(cl) in ypos:
            return ypos[id(cl)]
        ys = [y_of(c) for c in cl.clades]
        ypos[id(cl)] = (min(ys) + max(ys)) / 2
        return ypos[id(cl)]
    y_of(tree.root)
    fig, ax = plt.subplots(figsize=(COL_W * 1.0, 0.145 * len(leaves) + 0.7))
    leaf_ids = {id(l[4]) for l in leaves}

    def draw(cl):
        x0 = depth[cl]
        if id(cl) in leaf_ids:
            return
        ys = [ypos[id(c)] for c in cl.clades]
        ax.plot([x0, x0], [min(ys), max(ys)], color="black", lw=0.6)
        for c in cl.clades:
            ax.plot([x0, depth[c]], [ypos[id(c)], ypos[id(c)]], color="black", lw=0.6)
            draw(c)
    draw(tree.root)
    maxd = max(depth.values())
    texts = {}
    for kind, label, n, col, cl in leaves:
        x, y = depth[cl], ypos[id(cl)]
        bold = cl.name in red if kind == "T" else False
        if kind == "C":
            far = max(depth[t] for t in cl.get_terminals())
            ax.add_patch(Polygon([(x, y), (far, y + 0.38), (far, y - 0.38)], closed=True, fc=col, ec="black",
                                 lw=0.4, alpha=0.9))
            xt = far
        else:
            ax.plot([x], [y], marker="o", ms=3, mfc=col, mec="black", mew=0.3)
            xt = x
        texts[id(cl)] = ax.text(xt + maxd * 0.012, y, label.replace("\n", " "), va="center", fontsize=5.4,
                fontweight="bold" if (kind == "T" and cl.name in keep) else "normal",
                color="black")

    def sup(cl, txt, dx=-0.005, dy=0.35):
        ax.text(depth[cl] + maxd * dx, ypos[id(cl)] + dy, txt, ha="right", va="bottom", fontsize=5.6,
                color="black", fontweight="bold",
                bbox=dict(fc="#FFF5CC", ec="#999999", lw=0.3, pad=0.6))
    sup(n_red, f"{n_red.confidence:g}")
    sup(n_bg, f"{n_bg.confidence:g}")
    sup(n_ga, f"{n_ga.confidence:g}")
    sup(n_pair, f"{n_pair.confidence:g}")
    sup(n_ph, f"{n_ph.confidence:g}")
    sup(n_rp, f"{n_rp.confidence:g}")
    sup(n_green, f"{n_green.confidence:g}")

    # brackets on the right, placed just past the longest red-algal label
    ax.set_xlim(-0.05, maxd * 2.35)
    ax.set_ylim(-2.2, len(leaves))
    fig.subplots_adjust(left=0.02, right=0.98, top=0.99, bottom=0.07)
    fig.canvas.draw()
    inv = ax.transData.inverted()
    xb = max(inv.transform((texts[id(t)].get_window_extent().x1, 0))[0] for t in n_red.get_terminals()) + maxd * 0.07
    xs = xb + maxd * 0.06
    def bracket(cl_list, text):
        ys = [ypos[id(t)] for c in cl_list for t in c.get_terminals()]
        ax.plot([xs, xs], [min(ys) - 0.3, max(ys) + 0.3], color="black", lw=0.8)
        ax.text(xs + maxd * 0.03, (min(ys) + max(ys)) / 2, text, va="center", fontsize=5.6)
    bracket([n_bg], f"Bangiales +\nGracilariales\n{n_bg.confidence:g}")
    bracket([n_ga], f"Galdieria\n{n_ga.confidence:g}")
    ry = [ypos[id(t)] for t in n_red.get_terminals()]
    ax.plot([xb, xb], [min(ry) - 0.3, max(ry) + 0.3], color=OI["verm"], lw=2.2, solid_capstyle="butt")
    ax.text(xb + maxd * 0.04, ypos[id(n_pair)], f"all red-algal\nfusions {n_red.confidence:g}",
            va="center", fontsize=5.6)
    # footnotes for * and †, numbers read from files
    ident = re.search(r"is ([\d.]+) %\s+identical over its whole", (RES / "p21c_report.md").read_text(encoding="utf8")).group(1)
    oth = Counter(sets[t]["organism"] for t in green_out)
    oth_txt = ", ".join(f"{n} {o} fusions" if n > 1 else o for o, n in oth.items())
    import textwrap
    foot = [f"Bracket values are UFBoot.",
            f"* The green-lineage clade also holds {len(green_out)} non-green sequences: {oth_txt}.",
            f"† UPI0017429AE9 is {ident} % identical to the Rhodosorus fusion's ODC half and has no AdoMetDC "
            "part: a fragment of a fusion transcript, not a standalone ODC (p21c)."]
    fig.text(0.02, -0.035, "\n".join(textwrap.fill(f, 95, subsequent_indent="   ") for f in foot),
             ha="left", va="top", fontsize=5.4)
    # scale
    ax.plot([0, 0.5], [-1.2, -1.2], color="black", lw=0.8)
    ax.text(0.25, -1.5, "0.5 substitutions/site", ha="center", va="top", fontsize=5.6)
    ax.set_xlim(-0.05, maxd * 2.35)
    ax.set_ylim(-2.2, len(leaves))
    ax.axis("off")
    # legend of colours
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], marker="s", ls="", mfc=c, mec="black", mew=0.3, ms=5, label=g)
          for g, c in [("Rhodophyta", OI["verm"]), ("Viridiplantae", OI["green"]), ("Alveolata", OI["blue"]),
                       ("Heterolobosea", OI["purple"]), ("Stramenopiles", OI["sky"]), ("Bacteria", OI["orange"]),
                       ("other eukaryote", OI["grey"]), ("non-fusion (reference / standalone)", "#BBBBBB")]]
    ax.legend(handles=hs, loc="upper center", frameon=False, fontsize=5.4, ncol=3, bbox_to_anchor=(0.5, 0.0),
              handletextpad=0.2, columnspacing=0.8)
    pass   # axes position fixed above; bracket placement depends on it
    save(fig, "fig3_odc_tree")
    return green_out, [l for l in leaves if l[0] == "C"], pili


# ---------------------------------------------------------------------------------------------- Fig 4
SITES = "K69 H197 S200 G237 E274 P275 G276 R277 Y331 D332 C360 D361 Y389".split()


def fig4():
    p9 = read(RES / "p9_odc_sites_gated.tsv")
    core = {r["site"]: r["core"] == "True" for r in read(RES / "p21b_core_sites.tsv")}
    assert [s for s in SITES if not core[s]] == ["Y331"] and len(core) == 13
    calls = {r["accession"]: r for r in read(RES / "p21b_rescore.tsv")}
    grp = {r["accession"]: r["group"] for r in read(RES / "p10_all_fusions.tsv") if r["set"] == "our 23"}
    cell = {(r["accession"], r["odc_site"]): r for r in p9}
    accs = list(dict.fromkeys(r["accession"] for r in p9))
    assert len(accs) == 23 and set(accs) == set(calls) == set(grp)
    gorder = ["Rhodophyta", "Heterolobosea", "Alveolata", "Viridiplantae"]
    corder = {"degraded": 0, "intact": 1, "undetermined": 2}
    accs.sort(key=lambda a: (gorder.index(grp[a]), corder[calls[a]["call_core"]], calls[a]["organism"]))
    names = [calls[a]["organism"].replace(" CCMP3155", "") for a in accs]
    dup = {n for n, c in Counter(names).items() if c > 1}
    names = [f"{n} ({a})" if n in dup else n for n, a in zip(names, accs)]
    tally = Counter((grp[a] == "Viridiplantae", calls[a]["call_core"]) for a in accs)
    for (gr, c), v in sorted(tally.items()):
        note(4, f"{'green' if gr else 'non-green'} fusions called {c} (core list)", v, "p21b_rescore.tsv")
    st_count = Counter(r["state"] for r in p9)
    for k, v in st_count.items():
        note(4, f"cells {k} (13 sites x 23)", v, "p9_odc_sites_gated.tsv")

    STATE = {"kept": ("#1B4F72", None), "lost": (OI["orange"], None), "unresolved": ("white", "/////")}
    n = len(accs)
    fig, ax = plt.subplots(figsize=(COL_W * 1.12, 0.165 * n + 1.45))
    for i, a in enumerate(accs):
        y = n - 1 - i
        for j, s in enumerate(SITES):
            r = cell[(a, s)]
            fc, hatch = STATE[r["state"]]
            ax.add_patch(Rectangle((j, y), 1, 1, fc=fc, ec="white" if not hatch else "#888888", lw=0.6 if not hatch else 0.3,
                                   hatch=hatch))
            if r["state"] == "lost":
                ax.text(j + 0.5, y + 0.5, r["cand_aa"], ha="center", va="center", fontsize=5.6, fontweight="bold")
        c = calls[a]
        k, l, u = c["kept_lost_unres_core"].split("/")
        ax.text(len(SITES) + 0.3, y + 0.5, f"{c['call_core']}  {k}/{l}/{u}", va="center", fontsize=5.8,
                fontweight="bold" if c["call_core"] == "degraded" else "normal")
    # Y331 dropped
    j = SITES.index("Y331")
    ax.add_patch(Rectangle((j, -0.15), 1, n + 0.3, fc="none", ec="black", lw=0.9, ls=(0, (2, 1.2))))
    ax.set_xticks([j + 0.5 for j in range(len(SITES))],
                  [s + ("†" if not core[s] else "") for s in SITES], rotation=90)
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", length=0, pad=1)
    ax.set_yticks([n - 1 - i + 0.5 for i in range(n)], names)
    for t in ax.get_yticklabels():
        t.set_fontstyle("italic")
        t.set_fontsize(5.8)
    ax.tick_params(axis="y", length=0, pad=1)
    # group separators and labels
    start = 0
    for g in gorder:
        m = sum(grp[a] == g for a in accs)
        if not m:
            continue
        top = n - start
        bot = n - start - m
        if start:
            ax.plot([-0.05, len(SITES) + 6.7], [top, top], color="black", lw=0.9, clip_on=False)
        ax.text(len(SITES) + 7.0, (top + bot) / 2, f"{g}\n({m})", va="center", fontsize=6,
                color=GROUP_COL.get(g, "black"), fontweight="bold")
        ax.add_patch(Rectangle((len(SITES) + 6.65, bot + 0.08), 0.18, m - 0.16, fc=GROUP_COL.get(g), ec="none",
                               clip_on=False))
        start += m
    ax.text(len(SITES) + 0.3, n + 0.3, "call (core 12)\nkept/lost/unres.", va="bottom", fontsize=5.6)
    ax.set_xlim(0, len(SITES))
    ax.set_ylim(0, n)
    for s in ax.spines.values():
        s.set_visible(False)
    from matplotlib.patches import Patch
    hs = [Patch(fc=STATE["kept"][0], ec="none", label="kept (human residue)"),
          Patch(fc=STATE["lost"][0], ec="none", label="lost (letter = residue found)"),
          Patch(fc="white", ec="#888888", hatch="/////", label="unresolved")]
    ax.legend(handles=hs, loc="upper left", bbox_to_anchor=(-0.02, -0.01), ncol=3, frameon=False, fontsize=5.8,
              handlelength=1.2, columnspacing=0.8, handletextpad=0.4)
    ax.text(0, -2.4, "† Y331 dropped from the core list (p21b): Phe in the active P. falciparum and yeast ODCs",
            fontsize=5.6, va="top")
    fig.subplots_adjust(left=0.30, right=0.70, top=0.88, bottom=0.12)
    save(fig, "fig4_site_heatmap")


if __name__ == "__main__":
    fig1()
    fig2()
    info = fig3()
    fig4()
    with open(RES / "p26_numbers.tsv", "w", encoding="utf8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["figure", "quantity", "value", "source"])
        w.writerows(NUMBERS)
    print(RES / "p26_numbers.tsv")
    print("green clade non-members:", info[0])
    print("collapsed:", [(l[1].replace("\n", " "), l[2]) for l in info[1]])
    print("pruned:", info[2])
