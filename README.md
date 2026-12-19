# B(23) = 33

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25421799.svg)](https://doi.org/10.5281/zenodo.25421799)

**A minimum broadcast graph on 23 vertices has exactly 33 edges.**

Lu and Zhang (2000) narrowed B(23) to 33 or 34. We give an explicit 33-edge broadcast graph on 23 vertices, the first such construction we know of. We also give an independent computer-assisted proof that no 32-edge broadcast graph on 23 vertices exists, with machine-checkable certificates for the computational steps.

Combined with the published lower bound of Lu and Zhang, the construction alone establishes B(23) = 33. Our computer-assisted proof gives an independent, fully detailed verification of that lower bound.

| | Result | Evidence |
|---|---|---|
| Upper bound | B(23) ≤ 33 (new) | An explicit graph with 5-round calling schedules from all 23 sources, checkable with the Python standard library |
| Lower bound | B(23) ≥ 33 | Hand arguments, plus 91 exact-arithmetic integer-programming certificates and 791 SAT instances refuted with proofs checked by the formally verified checker `cake_lpr` |

To our knowledge, B(23) was the last value of B(n) for n ≤ 32 listed as open. Our separate finding B(17) ≤ 21 shows that the published value at n = 17 is incorrect, so B(17) is undetermined again. See [Relation to previous work](#relation-to-previous-work).

This work has not yet been peer reviewed. See [Status](#status).

---

## The problem

Let G be a simple graph on n vertices. Broadcasting from a source s happens in synchronous rounds. In each round each vertex informed at the start of the round may call at most one uninformed neighbour, and no vertex takes part in more than one call per round. The receiver becomes informed at the end of the round. G is a *broadcast graph* if, from every source, all vertices can be informed within T = ⌈log₂ n⌉ rounds. The broadcast function B(n) is the minimum number of edges of a broadcast graph on n vertices.

For n = 23, T = 5.

---

## Quick verification

Run these commands from the repository root in a Unix-like shell. The Python dependencies were tested with Python 3.12.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python verify_all.py --stage quick
```

The quick stage checks the stored schedules for the 23- and 18-vertex graphs and all 91 exact integer-programming certificates against the distributed models. It takes a few seconds in the reported tests.

To check just the 23-vertex construction, skip the environment setup and run either of these commands with the Python standard library.

```sh
python3 verify_broadcast.py cert_23_33.json --expect-n 23 --expect-edges 33
python3 verify_broadcast_search.py cert_23_33.json
```

The first command checks the stored schedules and should print `VERIFIED: n=23, edges=33, T=5, all 23 sources`. The second independently searches for a five-round schedule from each source, ignoring the stored schedules. It should report `failing sources: []`.

The full lower-bound verification regenerates and checks every SAT proof from scratch. See [Full verification](#full-verification) for what this involves.

---

## Upper bound: B(23) ≤ 33

The graph has vertices 0–22 and the following 33 edges:

```text
0-6   0-9   1-9   1-13  2-3   2-10  2-13  3-4   4-16  4-18  4-20
5-11  5-22  6-10  6-16  7-16  7-22  8-14  8-15  8-19  8-22  9-17
9-18  9-19  10-11 11-12 11-21 12-15 12-17 13-22 14-18 15-20 18-21
```

Its degree sequence is 5¹ 4⁵ 3⁷ 2¹⁰: one vertex of degree 5, five of degree 4, seven of degree 3 and ten of degree 2.

`cert_23_33.json` contains this graph and an explicit 5-round calling schedule from each of the 23 sources. `real33_relabelled.json` is an isomorphic relabelling of the same graph, used by the acceptance test described below.

---

## Lower bound: no 32-edge broadcast graph on 23 vertices

Adding an edge never destroys the broadcast property, so it suffices to rule out graphs with exactly 32 edges. The proof has six steps, numbered 0 to 5:

| Step | Content | How it is established |
|---|---|---|
| 0 | Degree bookkeeping | By hand |
| 1 | Local subtree bounds F1–F4 and their consequences, including S ≤ 8, 5 ≤ n₂ ≤ 13 and Δ ≤ 11 | By hand |
| 2 | Caps on the number of degree-2 vertices by neighbour-degree pair | 198 0/1 programs, refuted by SAT with LRAT proofs checked by `cake_lpr` |
| 3 | An integer program over degree vectors: 67 vectors, of which 59 are infeasible | 59 exact Farkas or branch-and-bound certificates |
| 4 | Splitting the 8 surviving vectors by the pair type at a chosen degree-2 vertex: 40 cases, of which 32 are infeasible and 1 is empty | 32 exact certificates, plus a one-line argument |
| 5 | Graph-level SAT for the 7 remaining cases: 17 jobs, three of them split into cubes | 593 SAT instances, all UNSAT, with LRAT proofs checked by `cake_lpr` |

The neighbour degrees of a degree-2 vertex are written as an unordered pair in increasing order: {3,4}, {4,4}, {3,5+}, {4,5+} or {5+,5+}, where 5+ means degree at least 5.

### Step 0: Setting up

Assume a broadcast graph on 23 vertices with 32 edges exists. It is connected, so it has no isolated vertices. From a degree-1 source at most 1 + 2⁴ = 17 vertices can be informed in five rounds. Thus every vertex has degree at least 2.

With 32 edges the degree sum is 64. Write S = $\sum_{i\ge4}(i-3)n_i$, where nᵢ is the number of vertices of degree i. Then

- n₂ = 5 + S, and
- $n_3=18-\sum_{i\ge4}(i-2)n_i$.

### Step 1: Local bounds

These are proved by hand. They are also the constraints F1–F4 in `typeilp2.py`.

**F1 (subtree size).** A vertex of degree d informed in round r has a subtree of at most

$$
f(d,r)=1+\sum_{j=1}^{\min(d-1,5-r)}2^{5-r-j}
$$

vertices. The vertex calls at most d − 1 others, each in a different later round, and a child informed in round r′ has a subtree of at most 2^(5−r′) vertices.

**F2 (source condition).** A source z calls some subset U of its neighbours directly. Assign these calls to distinct rounds $r(w)\in\{1,2,3,4,5\}$. By F1, a necessary condition for broadcasting from z is

$$
1+\max_{U,r}\sum_{w\in U} f(\deg w,r(w))\ge 23,
$$

where the maximum ranges over all such subsets and injective round assignments.

**F3 (degree-2 lemma).** Take a degree-2 vertex x as the source. One call can reach at most 17 vertices including x. A second call in round 3 or later would allow at most 1 + 16 + 4 = 21 vertices. Thus x must call both neighbours in rounds 1 and 2. Call them a and b in that order. Then 22 = |T_a| + |T_b| with |T_a| ≤ 16 and |T_b| ≤ 8, which forces |T_a| ≥ 14 and |T_b| ≥ 6. By F1, deg(a) ≥ 4 and deg(b) ≥ 3. In particular, no two degree-2 vertices are adjacent, and every degree-2 vertex has a neighbour of degree at least 4.

**F4 (full2).** Suppose a vertex w of degree at least 3 is informed in round 2 by a parent of degree at least 3. Bound w's subtree by 1 plus the best F1 total over rounds 3–5, using w's neighbours with the lowest-degree neighbour of degree ≥ 3 removed. The parent is one of those candidates, and removing the lowest-degree one gives the largest bound. If the result is below 2^(5−2) = 8, then w is not "full2", and its subtree has at most 7 vertices.

Consequences:

- If every neighbour of a vertex z had degree 2, then by F2 z would inform at most 1 + 9 + 5 + 3 + 2 + 1 = 21 < 23 vertices. So α(z) ≤ deg(z) − 1, where α(z) is the number of degree-2 neighbours of z.
- Degree-2 vertices are pairwise non-adjacent, so $2n_2=\sum_z\alpha(z)\le\sum_{d\ge3}(d-1)n_d=36-S$. Combined with n₂ = 5 + S, this gives **S ≤ 8**. Hence the maximum degree is at most 11 and 5 ≤ n₂ ≤ 13.
- The degree vector {n₂ = 5, n₃ = 18} has no vertex of degree ≥ 4, so F3 excludes it. It is nevertheless kept among the 67 vectors of Step 3 and certified infeasible along with the rest.

### Step 2: Capping n₂ by pair type

From a degree-2 source x, the calls in rounds 1 and 2 start subtrees with capacities 16 and 8. Including x gives 25 slots. A 23-vertex schedule leaves two slots unused, and every occupied non-root slot must have an occupied parent. Up to rooted isomorphism there are **66 shapes**. The generator `enc3.shapes` keeps one representative of each because a rooted isomorphism lets us relabel the graph to fit that representative.

<details>
<summary>Recount the 66 shapes with the Python standard library</summary>

Represent each slot by the increasing tuple of call rounds along its path from the root. Removing the last round gives its parent. The following recount enumerates all pairs of deletions independently of `enc3.shapes` and sorts the child signatures recursively to ignore sibling order.

```python
from itertools import combinations

slots = {(), (1,), (2,)}
for r in range(2, 6):
    slots.update({p + (r,) for p in slots if p and p[-1] < r})
assert len(slots) == 25

def signature(node, tree):
    return tuple(sorted(signature(q, tree) for q in tree
                        if q and q[:-1] == node))

shapes = set()
for pair in combinations(slots - {(), (1,), (2,)}, 2):
    tree = slots.difference(pair)
    if all(q[:-1] in tree for q in tree if q):
        shapes.add(signature((), tree))
assert len(shapes) == 66
print(len(shapes))
```

</details>

For each tree shape and each pair (deg a, deg b), a 0/1 program selecting 10 extra edges in addition to the 22 tree edges encodes the necessary conditions: minimum degree 2, F3, and α(v) ≤ deg(v) − 1. The helper variables r and p in `treeilp.py` are continuous, but they may be taken to be 0/1 without loss of generality: when y, h and q are integral, r = min(y, q) and p = max(0, y − h) satisfy every row. Adding the row n₂ ≥ cap + 1 makes each program infeasible:

| Pair at x | Cap on n₂ | Result |
|---|---|---|
| {3,4} (deg a = 4, deg b = 3) | 11 | Infeasible for all 66 shapes. |
| {4,4} | 12 | Infeasible for all 66 shapes |
| {3,5+} (deg a ≥ 5, deg b = 3) | 12 | Infeasible for all 66 shapes |

These 198 programs were translated exactly to conjunctive normal form (CNF) (`ilp2cnf.py`) and solved with CaDiCaL, producing DRAT proofs. drat-trim converted each proof to LRAT, and `cake_lpr` checked it. The models and cap rows are in `ilp/p25x/`.

For {4,5+} and {5+,5+} the computed cap is 13, which is no better than the bound n₂ ≤ 13 from Step 1, so it is not used.

### Step 3: An integer program over degree vectors

`gen/typeilp_batch.py` works with vertex *types*. A type records a vertex's degree, the number of its neighbours in each degree class, and $f_8$, the number of its full2 neighbours of degree ≥ 3. For a neighbour v called by x in round r, define $g(v,r)$ as 1 plus the largest total F1 contribution from a subset of v’s neighbours other than x, assigned to distinct rounds after r. Apply F4 to any child of degree at least 3 called in round 2. Such a child can contribute 8 only if $f_8(v)>0$. Otherwise its contribution is at most 7.

The program imposes the following constraints.

- F2 for every type;
- for degree-2 vertices, the round-1/round-2 transport condition $g(a,1)+g(b,2)\ge22$ for at least one permissible call order;
- consistent edge counts between degree classes, counted from both sides, with an even count inside each class;
- at most n_k − 1 neighbours inside a vertex's own class k;
- consistent counts of edges to full2 vertices, again from both sides;
- the caps from Step 2.

There are 67 degree vectors with S ≤ 8. Of these, 59 are infeasible and 8 survive (`survivors.json`).

### Step 4: Splitting by the pair at x

Order the pair types as {3,4} < {4,4} < {3,5+} < {4,5+} < {5+,5+}. Without loss of generality, let x be a degree-2 vertex whose pair comes first in this order, and forbid every earlier pair at all degree-2 vertices. This gives 40 (vector, case) programs, generated by `gen/typeilp_cases.py`, of which 32 are infeasible.

One of the 8 surviving cases is empty for a simple reason. The {4,4} case of {n₄ = 1, n₅ = 3, n₃ = 7, n₂ = 12} needs two distinct degree-4 neighbours, but there is only one degree-4 vertex. Seven cases remain: the {3,5+} case of {n₅ = 3, n₃ = 9, n₂ = 11} and six {3,4} cases.

**Certificates for Steps 3 and 4.** Every infeasibility claim in these steps is certified in exact rational arithmetic by `verify_ilp_certs.py`, which shares no code with the generator. The models are in `ilp/ilpx/` and the certificates in `ilp/farkas_certs/` and `ilp/bnb_certs/`.

- **82 programs** are infeasible already as linear programs. Writing the row bounds as $\mathrm{lo}\le Ax\le\mathrm{hi}$, each program comes with rational Farkas multipliers u, v ≥ 0 such that the maximum over the variable box of (Aᵀ(u − v))·x is less than u·lo − v·hi.
- **9 programs** need integrality. Each comes with a branch-and-bound tree of at most 5 nodes, branching on x_j ≤ k or x_j ≥ k + 1, with a Farkas certificate at every leaf. The verifier rebuilds the tree from the leaf paths and checks that the leaves partition the integer box.

The verifier also re-derives the list of 67 degree vectors and the 40 cases itself. It checks that the certified programs are exactly the 91 = 59 + 32 that the proof needs. It rejects tampered certificates, such as one with a multiplier dropped or a leaf deleted. The certificate checker uses no numerical LP solver.

### Step 5: SAT at the graph level

For each of the 7 remaining cases and each admissible tree shape, the search uses `gen/deghybrid2.py`. For verification, `gen/certify.py` reconstructs a formula with the following constraints.

- vertex 0 = x, with its broadcast tree fixed to the given shape and no other edges. Its schedule is determined by the tree, so only the other 22 sources need schedule encodings;
- exact degree counts, F3 and the case exclusions, encoded with exact "has a neighbour in degree class k" indicators;
- full binomial-slot schedule encodings for every source that failed in some candidate graph during the search.

Every broadcast graph admits schedules from all sources. Omitting some source constraints only weakens the formula, so a refutation of the weaker formula also rules out a broadcast graph.

**Admissible shapes.** A tree shape is used only if the tree degrees of a and b do not exceed their degree classes (class 5+ is unconstrained). Any other shape would give a or b more neighbours than its degree. For {3,4} this leaves exactly one shape, the tree of Lu and Zhang's Fig. 1. For {3,5+} it leaves 11. The 7 cases therefore give 17 jobs: 11 shapes for the {3,5+} case and one shape for each of the six {3,4} cases. The verification driver re-derives this job set from the shape list before solving.

A cube is a conjunction of literals that fixes some variable values. Each split job requires a refutation for every cube together with the base constraints, plus a coverage refutation showing that no base assignment falls outside all the cubes. All 17 jobs are UNSAT.

- 14 jobs are certified directly as single formulas.
- The {3,4} jobs for {n₄ = 4, n₅ = 1} and {n₄ = 6, n₃ = 6} produced proofs too large to log in memory. Each was split into 64 cubes over the placement of degree-2 vertices, plus a coverage formula, giving 2 × 65 certified formulas.
- The {3,4} job for {n₄ = 5, n₃ = 8, n₂ = 10} is split into 448 cubes, each fixing which tree positions hold degree-2 vertices. All 448 are UNSAT. A coverage formula, base ∧ ¬cube₁ ∧ … ∧ ¬cube₄₄₈, is also UNSAT, which shows that the cubes cover every possibility.

This gives 14 + 130 + 449 = 593 formulas. In the file names in `certs/`, the first 16 jobs are `job0`–`job13`, `j14c*` and `j15c*`, and the last one is `cube*`.

Every formula is regenerated deterministically from the construction code (`gen/certify.py` replaces the solver with a clause recorder), solved from scratch with proof logging, and checked with drat-trim and `cake_lpr`.

This completes the proof that B(23) ≥ 33.

---

## Full verification

After the [Python setup](#quick-verification), install GCC, Bash, [`drat-trim`](https://github.com/marijnheule/drat-trim) with LRAT output support and [`cake_lpr`](https://github.com/tanyongkiam/cake_lpr). Put both checkers on `PATH`, or set `DRAT_TRIM` and `CAKE_LPR` to their absolute paths. `DRAT_TIMEOUT`, `CML_HEAP_SIZE` and `CML_STACK_SIZE` are passed on to the external checkers.

Use a writable checkout. The graph stage builds `libbcast.so` from `bcast.c` in the repository root. The helper `lazy2.py` also opens `cuts_23.txt` there in append mode. The `--output-dir` option does not redirect these files.

The repository contains the input models, formula generators, job lists, exact ILP certificates and summaries of the original SAT-proof checks. **The raw DRAT and LRAT proofs are not included**, because they are very large. The summaries in `certs/*.summary`, `ilp/p25_results/` and `CERT_MANIFEST.json` are records of the original runs, not proof objects. Step 2 translates the stored models and cap rows to CNF. Step 5 rebuilds the formulas from code and job descriptions. Choose either the separate full runs or the combined run below.

```sh
# Smoke tests of the two SAT pipelines:
python verify_all.py --stage p25   --limit 1 --output-dir build/p25-smoke
python verify_all.py --stage graph --limit 1 --output-dir build/graph-smoke

# Full runs:
python verify_all.py --stage p25   --output-dir build/p25
python verify_all.py --stage graph --output-dir build/graph

# Or every stage at once:
python verify_all.py --stage all --output-dir build/full
```

The original checker revisions were not recorded. The pinned Python packages document the portability tests. The original solver environment is unknown.

Each output directory must be new. A batch stops at the first failed or missing check, and it accepts only a checker-verified UNSAT. An old summary, a SAT result or a solver's bare UNSAT does not count. The graph stage also validates the job-family and cube-coverage listings before launching any solver. Add `--keep-proofs` to keep each generated CNF, DRAT and LRAT file; by default they are deleted once checked.

**Expected resources.** The per-instance summaries of the original run record the following:

| Stage | Formulas | Solver time | Checking time | Proof sizes (DRAT / LRAT) |
|---|---:|---:|---:|---|
| `graph` (Step 5) | 593 | ≈ 2.3 h | ≈ 2.3 h | ≈ 27 GB / ≈ 34 GB in total; largest single files 2 GB / 4 GB |
| `p25` (Step 2) | 198 | < 1 min | < 1 min | small |

The reported solving and checking times sum to roughly **5 hours of elapsed time across individual tasks**, excluding formula generation and other overheads. This sum measures neither CPU usage nor the end-to-end duration of the original run. See [Status](#status) for the wall-clock estimate.

**Disk space.** The CNF, DRAT and LRAT files coexist during checking. For example, `certs/job13.summary` reports a 2 GB DRAT file and a 4 GB LRAT file for the same job. For a sequential run with default cleanup, allow at least **10 GB** of free temporary space as a planning estimate. Peak usage was not measured. With `--keep-proofs`, budget about **61 GB for the proof files alone**, plus CNFs, logs and other intermediate files. Peak RAM usage is unknown.

Lightweight regression tests: `python -m unittest discover -s tests`.

---

## What you have to trust

- **The hand arguments** in Steps 0 and 1, the without-loss-of-generality choices in Steps 4 and 5, and the enumeration of the 66 tree shapes, which was recounted independently.
- **`cake_lpr`**, a formally verified LRAT checker, for the SAT refutations in Steps 2 and 5. drat-trim produces the LRAT files and checks them too. CaDiCaL does not need to be trusted.
- **`verify_ilp_certs.py`**, which checks the integer-program certificates in exact `Fraction` arithmetic with explicit branch-coverage checks. It is about 130 lines long.
- **The faithfulness of the encodings.** The certificates prove that *these* programs and formulas are infeasible. That the models, the case enumeration and the formula generators correctly encode the mathematics is not certified. It is supported by the validation below. In particular, `gen/certify.py` extracts and modifies code from `lazy2.py` and uses the source encoding from `gen/deghybrid.py`. Reviewing the graph formulas requires checking these files together with the driver’s case and cube coverage checks.

---

## How the generators were validated

**Tree-fixing on known values** (`validate.py`, using the same base solver and schedule encodings as the proof):

- For n = 10, 11, 12 and 13 (4 rounds), it refutes B(n) − 1 edges and finds a verified graph with B(n) edges in every case.
- For n = 20 (5 rounds), it finds a graph with B(20) = 26 edges.
- The tree-fixing method is valid only when 1 + 2^(T−1) < n, which excludes n = 17.

**The full pipeline at n = 13** (`gen/pipeline.sh`). The case n = 13 has the same degree-2 lemma as n = 23 (round-1 neighbour of degree ≥ 4, the other of degree ≥ 3), and B(13) = 18 is a classical result.

- At 17 edges, all 22 degree vectors are refuted.
- At 18 edges, 7 vectors survive and 4 verified graphs are found.
- As a cross-check, all 42 degree vectors at 18 edges were run through the original full-SAT encoding (`crosscheck.py`), which uses no tree fixing and no type program and adds lexicographic symmetry-breaking. The expected outcome is 4 SAT and 38 UNSAT. The archived log `validation/cross13.log` records 4 SAT, 37 UNSAT, one timeout and an initial exception, so it does not by itself document a complete comparison of all 42 instances.

**The timed-out case can be ruled out by hand.** Its degree vector is n₂ = 12, n₁₂ = 1. The degree-12 vertex is adjacent to every other vertex. Each remaining vertex has one more neighbour, so those 12 vertices form a perfect matching after the universal vertex is removed. From a degree-2 source, calling the universal vertex first reaches at most 1 + 8 + 3 = 12 vertices in four rounds. Reversing the order reaches at most 1 + 5 + 4 = 10. Neither reaches 13. This accounts for the remaining mathematical outcome. The independent SAT comparison still lacks a completed run for that instance.

**Acceptance test at 33 edges** (`accept_test.py`). The degree vector of the 33-edge graph survives Step 3, and the graph satisfies every Step 5 constraint layer with all 22 source encodings switched on. This checks that the lower-bound encodings do not exclude a genuine broadcast graph.

**Symmetry-breaking.** The proof itself uses no lexicographic symmetry-breaking. Its only reductions are the without-loss-of-generality choices described above. Lex constraints appear only in the cross-check encoding. They are sound on all 1,252 graphs with at most 7 vertices: every such graph has a relabelling that satisfies them. Runs with and without lex at small n agree on satisfiable instances (`validation/sbcompare.log`). For example, at n = 10 with 12 edges, both find a verified graph. The UNSAT direction could not be compared at a practical cost: without lex, refuting n = 10 at 11 edges timed out after 900 s, against 0.2 s with lex.

---

## Relation to previous work

- **Lu & Zhang (2000)** showed that B(23) is 33 or 34. Their paper is a short announcement. It states its propositions without proof and settles the hardest cases (maximum degree 4 with n₄ = 5 or 6) in a single sentence. Our independent lower-bound argument combines hand proofs with the computational checks described above. We claim no priority for the lower bound itself.
- **The upper bound is new, to our knowledge.** We have found no published 33-edge broadcast graph on 23 vertices. As of December 2026, OEIS [A007192](https://oeis.org/A007192) lists terms only up to n = 22 and records a(23) ≤ 34. Barsky, Grigoryan and Harutyunyan (2014) gave tight lower bounds for n = 24 and 25. To our knowledge, n = 23 has since been the only n ≤ 32 listed as open. If you know of an earlier 33-edge construction, please open an issue.
- **Order 17 is open again.** The side result below shows B(17) ≤ 21, against the published value of 22, and its exact value is not established here. Any other value whose proof relies on B(17) = 22 should be re-examined.

References:

- C. Lu and K. Zhang, *The broadcast function value B(23) is 33 or 34*, Acta Mathematicae Applicatae Sinica (English Series) 16(3) (2000). [doi:10.1007/BF02679898](https://doi.org/10.1007/BF02679898)
- G. Barsky, H. Grigoryan and H. A. Harutyunyan, *Tight lower bounds on broadcast function for n = 24 and 25*, Discrete Applied Mathematics 175 (2014), 109–114. [doi:10.1016/j.dam.2014.05.018](https://doi.org/10.1016/j.dam.2014.05.018)
- J.-C. Bermond, P. Hell, A. L. Liestman and J. G. Peters, *Sparse broadcast graphs*, Discrete Applied Mathematics 36(2) (1992), 97–130. [doi:10.1016/0166-218X(92)90226-Z](https://doi.org/10.1016/0166-218X(92)90226-Z)
- OEIS Foundation, [A007192: Number of edges in minimal broadcast graph with n nodes](https://oeis.org/A007192), examined December 2026.

---

## Side results: B(17) ≤ 21 and B(18) = 22

While validating the pipeline at n = 18 we found a broadcast graph with 18 vertices and 22 edges (`B18_22_certificate.json`; check it with `python3 verify_broadcast.py B18_22_certificate.json --expect-n 18 --expect-edges 22`). This contradicts the published value B(18) = 23 (Bermond, Hell, Liestman and Peters 1992, Theorem 2). Suppressing its degree-2 vertex 0, as permitted by Lemma 1 of the same paper, gives a broadcast graph with 17 vertices and 21 edges. So B(17) ≤ 21, against the published value of 22.

These results, together with a matching lower bound proving **B(18) = 22**, are developed in a separate repository: [phatbuddha/mbg-18](https://github.com/phatbuddha/mbg-18).

---

## Status

- **Peer review.** This work has not yet been peer reviewed. Corrections and questions are welcome as GitHub issues.
- **AI assistance.** Substantial parts of the code, its review and this document were prepared with the assistance of AI tools. The authors take full responsibility for the content.
- **The original SAT run.** The original generation and checking of the SAT proofs was carried out by an AI agent on cloud infrastructure. Its degree of parallelism and hardware were not recorded. It took roughly 9 to 12 hours of wall-clock time. The per-instance resource figures under [Full verification](#full-verification) come from that run's own summaries. The raw proofs from that run are not distributed.
- **Replication.** Steps 2 and 5 currently rely on the original checked results. The supplied code regenerates and checks the 791 SAT proofs. Independent replication is pending. We plan to repeat the full run on documented hardware and report the outcome here. The upper-bound witnesses and 91 exact certificates can be checked separately with `--stage quick`.

---

## Repository layout

| Path | Contents |
|---|---|
| `cert_23_33.json`, `real33_relabelled.json` | The 33-edge graph with schedules from all sources, and an isomorphic relabelling |
| `verify_broadcast.py`, `verify_broadcast_search.py` | Standalone schedule checker and independent exhaustive-search checker |
| `verify_all.py` | Verification driver (`quick`, `p25`, `graph`, `all` stages) |
| `verify_ilp_certs.py`, `ilp/` | Exact ILP certificates, models and their verifier |
| `typeilp2.py`, `treeilp.py`, `enc3.py`, `ilp2cnf.py` | Constraint definitions, the Step 2 programs, tree shapes and the ILP-to-CNF translation |
| `gen/` | Generators for the Step 3–5 models and formulas, the job list (`gen/jobs2.py`), and the n = 13 pipeline |
| `lazy2.py`, `gen/deghybrid.py`, `gen/certify.py` | Base constraints, source schedules and graph formula reconstruction |
| `bc.py`, `bcast.c` | Python wrapper and native broadcast routines compiled into `libbcast.so` |
| `certs/`, `CERT_MANIFEST.json` | Graph-job specifications and summaries of the original SAT-proof checks |
| `certjob.sh`, `ilpcert.sh`, `check_lrat.sh` | Proof generation and checking scripts called by the driver |
| `validation/`, `validate.py`, `crosscheck.py`, `accept_test.py` | Validation runs and logs |
| `B18_22_certificate.json` | The 18-vertex, 22-edge broadcast graph |
| `tests/` | Regression tests |

Use the documented verification drivers. The older top-level `deghybrid2.py` is retained for comparison with `gen/deghybrid2.py`.

---

## Citing

Please cite a specific release, or its archived DOI, rather than the moving default branch.

## License

MIT. See `LICENSE`.
