# p29: topology test and ancestral sequence reconstruction

Run 30 Nov 2026 with IQ-TREE 2.3.6 on the p21c alignment (331 sequences, 365 columns) under the
same model p21c selected, **Q.pfam+R6**. Outputs in `results/p29_*`.

Note: p21c was run with IQ-TREE 2.4.0 on Windows; this is 2.3.6 on Linux. Same model, same alignment.

---

## Headline

**1. The single-loss topology cannot be rejected. The claim "at least two independent degradation
events" is not supported by a topology test.**

**2. Ancestral reconstruction supports two independent losses anyway, by a different route:** the
ancestor shared by the red algae and *Percolomonas* is reconstructed as still carrying the PLP lysine,
and the two lineages then lost it to *different* residues.

These two results do not contradict each other. The topology test asks whether the tree *shape* requires
two events; the reconstruction asks what the ancestral *residue* was on a fixed tree. The first says no,
the second says probably yes.

---

## 1. AU topology test: one loss versus two

**Question.** The paper says degradation happened at least twice, because the red-algal fusions form a
clade (UFBoot 98) and *Percolomonas* falls outside it. If instead all the degraded fusions could form a
single clade, one loss would explain everything.

**Method.** A constraint tree forced the eight degraded fusions with a confident structural call
(seven Rhodophyta plus *Percolomonas cosmopolitus*) to be monophyletic. The ML tree was inferred under
that constraint, then compared with the unconstrained p21c tree by the approximately unbiased test,
10,000 RELL replicates.

**Result.**

| tree | logL | deltaL | p-AU | in 95% confidence set |
|---|---|---|---|---|
| unconstrained (p21c) | −70308.62 | 0 | **0.536** | yes |
| constrained: all degraded fusions in one clade | −70310.30 | 1.69 | **0.464** | yes |

**The single-loss tree is 1.69 log-likelihood units worse and is not rejected (p = 0.46).** Both
topologies sit in the 95% confidence set. The data cannot tell one degradation event from two.

The constrained search was stopped at −70309.6 before full convergence, which makes the constrained tree
if anything slightly *worse* than its true optimum — so this test is biased towards rejection, and it
still did not reject. The conclusion is safe in the direction that matters.

**What the paper must now say.** Not "indicating at least two independent degradation events". Instead:
the red-algal fusions form a well-supported clade and the ML topology places *Percolomonas* outside it,
but a topology constraining all degraded fusions to a single clade cannot be rejected (AU p = 0.46), so
the number of events is not resolved by tree shape alone.

---

## 2. Ancestral sequence reconstruction

**Method.** IQ-TREE `-asr` on the unconstrained p21c tree, same model. The 13 human-ODC functional
positions were mapped onto alignment columns through human ODC P11926 (all 13 survive the gap-trimming;
the mapping was verified residue by residue). Two nodes were read:

- **Node204** — the ancestor of the red algae, *Percolomonas* and *Heribaudiella* (14 tips).
- **Node206** — the ancestor of the red-algal fusion clade (12 tips; this is the UFBoot 98 clade).

Full table in `results/p29_asr_sites.tsv`.

### The key positions

| site | human | Node204 (red + *Percolomonas*) | Node206 (red-algal clade) | *Percolomonas* | *Galdieria* | *Gracilariopsis* |
|---|---|---|---|---|---|---|
| **K69** (PLP Schiff base) | K | **K** (0.77) | **R** (0.76) | **S** | R | R |
| **R277** | R | **S** (0.78) | S (0.93) | S | S | A |
| **C360** (catalytic Cys) | C | **C** (1.00) | **C** (1.00) | C | **G** | C |

**Reading it:**

- **The shared ancestor still had the PLP lysine** (K, p = 0.77) and the catalytic cysteine (C, p = 1.00).
  So the lineage leading to the red algae and *Percolomonas* was still carrying the two residues an ODC
  needs, after the fusion existed.
- **The lysine was then lost twice, differently.** The red-algal clade's ancestor is reconstructed as
  **R**; *Percolomonas* has **S**. Two different substitutions from a lysine-bearing ancestor is the
  signature of two independent losses — and this holds even though the topology test could not
  distinguish one event from two.
- **Degradation began earlier and was gradual.** R277 is already **S** at Node204, before the red
  algae and *Percolomonas* split. So the domain was being eroded before the lysine went.
- **The catalytic cysteine went last, and only in one genus.** C360 is confidently C at both ancestral
  nodes and in every tip except the four *Galdieria* sequences, which have G. That is a separate, later
  event confined to *Galdieria*.

**A sequence of events, then:** erosion at peripheral positions first (R277 and probably E274), then
independent loss of the PLP lysine in the red algae and in *Percolomonas*, then loss of the catalytic
cysteine in *Galdieria* alone.

---

## 3. Two things found while checking, neither currently in the paper

### *Gracilaria gracilis* keeps the PLP lysine

UPI00403B59D6, a red-algal fusion **inside the clade**, has **K at position 69 and C at 360** — both
catalytic residues the paper says the red-algal fusions have lost. It is substituted at the other
positions (6 of 13 kept), so it is not an intact ODC half, but it is not degraded where it counts most.

It was never scored because it is UniParc-only with no AlphaFold model, so the "7 of 7 red-algal fusions
degraded" statement is true as written — it covers only those with models. **But a reader who looks at
the alignment will find this sequence**, and it should be named and discussed rather than left for a
reviewer to find. It is also the obvious first target for a structural model.

### *Heribaudiella fluviatilis* looks degraded too

UPI0034ACD96C, a brown alga (Stramenopiles), sister to the red-algal group in this tree, has **A at 69,
Q at 277 and S at 360** — all three key positions substituted. If that holds up with a model, it is a
degraded fused ODC half in a **third** supergroup, which would strengthen the repeated-degradation
argument considerably. Also unscored, also no model.

Both belong on the AlphaFold list, ahead of some of what is already on it.

---

## 4. Limits

- **The ASR inherits the tree uncertainty the AU test just demonstrated.** States were reconstructed on
  one fixed topology, and that topology is not significantly better than its single-loss alternative. The
  K69 reconstruction at Node204 (0.77) and Node206 (0.76) is moderate, not strong. The honest phrasing is
  "reconstructed as", not "was".
- **Y331 cannot be used.** Its reconstruction is 0.38–0.42 at both nodes, barely above noise.
- **E274 is weak too** (0.52–0.60) and should not carry an argument.
- Positions with high confidence and worth quoting: C360 and D361 (1.00), G237, P275, G276, D332 (0.92–1.00),
  H197 (0.92–0.97).
- The constrained tree used for the AU test was stopped before convergence (see §1); this biases towards
  rejection, which did not happen.
- Only the one constraint was tested. A second constraint including the bacterial degraded fusion
  (*Tistrella*, A0A2E3ETT7) was prepared but not run.

## 5. Files

- `results/p29_report.md` — this file
- `results/p29_asr_sites.tsv` — all 13 sites, both ancestral nodes with probabilities, and six tip residues
- `results/p29_au_test.iqtree` — the AU test output
- `results/p29_constrained_single_loss.treefile` — the ML tree under the single-loss constraint
- `results/p29_constraint.nwk` — the constraint used
- `results/p29_asr_labelled.treefile` — the tree with internal node labels (Node204, Node206 referenced above)
