# B(23) = 33

This repository proves that the minimum number of edges in a broadcast graph on 23 vertices is 33. The upper bound comes from an explicit graph. The lower bound combines some short hand arguments with a sequence of computations, with independently checkable exact ILP certificates and reproducible SAT proof generation and checking. The large raw SAT proof files are not included; their historical checker summaries and regeneration inputs are included.

## Quick verification

From the repository root, with Python 3.12:

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python verify_all.py --stage quick
```

This checks both explicit upper-bound witnesses and all 91 exact integer-program infeasibility certificates. The witness checks need only the Python standard library:

```sh
python verify_broadcast.py cert_23_33.json --expect-n 23 --expect-edges 33
python verify_broadcast.py B18_22_certificate.json --expect-n 18 --expect-edges 22
```

The second witness is a separate upper-bound result, B(18) ≤ 22, not a proof of equality. `verify_broadcast_search.py` is an alternative exhaustive broadcast search for the 23-vertex graph. `python verify_ilp_certs.py` checks the stored Farkas and branch-and-bound certificates with exact rational arithmetic, without calling a numerical optimizer.

## Full lower-bound verification

The archive contains input models, formula generators, job lists, exact ILP certificates and historical SAT-proof checking summaries. **The large raw DRAT and LRAT files are not included.** The summaries are records of previous runs, not independently checkable proof objects. Regenerate and check the proofs rather than treating those logs as certificates.

In addition to the Python dependencies, install a C compiler (`gcc`), Bash, the `drat-trim` executable (with LRAT output support) and the `cake_lpr` executable. Put both checkers on PATH, or set `DRAT_TRIM` and `CAKE_LPR` to their executable paths. The original checker revisions were not recorded. The Python dependency pins in this release are the versions used for the portability smoke tests, not a reconstruction of the original solver environment.

```sh
# Quick smoke tests of the proof-generation and checking pipelines:
python verify_all.py --stage p25 --limit 1 --output-dir build/p25-smoke
python verify_all.py --stage graph --limit 1 --output-dir build/graph-smoke

# Full runs (potentially expensive):
python verify_all.py --stage p25 --output-dir build/p25
python verify_all.py --stage graph --output-dir build/graph

# Or run every stage:
python verify_all.py --stage all --output-dir build/full
```

Each output directory must be new. A batch stops on a failed or missing check. It requires the checker to report verified UNSAT; an old summary, a SAT result, or a solver's bare UNSAT response does not suffice. The graph stage also validates the job-family and cube-coverage listings before launching solvers. Output includes fresh solving and checking logs. Add `--keep-proofs` if you want to retain each generated CNF, DRAT, and LRAT (these can be very large); otherwise checked proof files are deleted after successful verification. `DRAT_TIMEOUT`, `CML_HEAP_SIZE`, and `CML_STACK_SIZE` can be set for the external checkers.

## The problem

Let G be a simple graph on n vertices. Broadcasting from a source s happens in synchronous rounds. In each round, every informed vertex may call at most one neighbour, and no vertex takes part in more than one call per round. So a vertex is never called twice in the same round, and an informed vertex is never called. G is a *broadcast graph* if, from every source, all vertices are informed within T = ⌈log₂ n⌉ rounds. B(n) is the smallest number of edges a broadcast graph on n vertices can have.

For n = 23 we have T = 5.

## Upper bound: B(23) ≤ 33

`cert_23_33.json` contains a 33-edge graph and an explicit 5-round calling schedule for each of the 23 sources. To check it, run

```
python3 verify_broadcast.py cert_23_33.json
```

The verifier is a standalone standard-library schedule checker and shares no code with the search. An independent exhaustive search checker is also supplied as `verify_broadcast_search.py`.

## Lower bound: no 32-edge broadcast graph exists

Lu & Zhang (Acta Math. Appl. Sinica 16(3), 2000) announced B(23) ≥ 33 in a "Study Bulletin". That paper states its propositions without proof, and it settles the hardest cases (maximum degree 4 with n4 = 5 or 6) in a single sentence. Here, every step is either proved by hand below or is a computation whose infeasibility can be checked with the supplied certificates or regenerated SAT proofs. This is an independent proof of the reported value, not a claim of priority for the numerical value.

Throughout, the neighbour degrees of a degree-2 vertex are written as an unordered pair in increasing order: {3,4}, {4,4}, {3,5+}, {4,5+}, {5+,5+}, where 5+ means degree at least 5.

### Step 0: Setting up

Adding an edge never destroys the broadcast property, so it is enough to show that no broadcast graph has exactly 32 edges.

Two facts get used repeatedly. First, the subtree bound: if a vertex w is informed in round r, then the vertices it informs, directly or indirectly, number at most 2^(T−r). Second, every vertex has degree at least 2, because a degree-1 source can inform at most 1 + 2⁴ = 17 < 23 vertices.

With 32 edges the degree sum is 64. Writing S = Σ_{i≥4} (i−3)·n_i, this gives n2 = 5 + S and n3 = 18 − Σ_{i≥4} (i−2)·n_i.

### Step 1: Local bounds

These are proved by hand. They are also the constraints F1–F4 in `typeilp2.py`.

**F1 (subtree size).** A vertex of degree d informed in round r has a subtree of at most

f(d, r) = 1 + Σ_{j=1}^{min(d−1, 5−r)} 2^(5−r−j)

vertices. It can call at most d − 1 others, each in a different later round, and a child informed in round r′ has a subtree of at most 2^(5−r′) vertices.

**F2 (source condition).** From a source z, the number of informed vertices is at most 1 plus the largest value of Σ f(deg w, r) over all ways of assigning z's neighbours to distinct rounds 1–5. That number has to reach 23.

**F3 (degree-2 lemma).** Take a degree-2 vertex x as the source. It calls its two neighbours a and b in rounds 1 and 2, say a first. Then 22 = |T_a| + |T_b| with |T_a| ≤ 16 and |T_b| ≤ 8, which forces |T_a| ≥ 14 and |T_b| ≥ 6. By F1, a needs at least 3 children and b at least 2, so deg(a) ≥ 4 and deg(b) ≥ 3. In particular, no two degree-2 vertices are adjacent, and every degree-2 vertex has a neighbour of degree at least 4.

**F4 (full2).** Suppose a vertex w of degree ≥ 3 is informed in round 2 by a parent of degree ≥ 3. Bound w's subtree by 1 plus the best F1 total over rounds 3–5, using w's neighbours with the lowest-degree neighbour of degree ≥ 3 removed. The parent is one of those candidates, and removing the lowest-degree one gives the largest bound. If the result is below 2^(5−2) = 8, then w is not "full2" and its subtree has at most 7 vertices.

A few consequences follow.

- If every neighbour of z has degree 2, then by F2 z informs at most 1 + 9 + 5 + 3 + 2 + 1 = 21 < 23 vertices. So α(z) ≤ deg(z) − 1, where α(z) counts z's degree-2 neighbours.
- Degree-2 vertices are pairwise non-adjacent, so 2·n2 = Σ_z α(z) ≤ Σ_{deg≥3} (deg − 1)·n_deg = 36 − S. Combined with n2 = 5 + S, this gives S ≤ 8. Hence the maximum degree is at most 11, and n2 ≥ 5.
- The degree vector with nothing of degree ≥ 4, namely {n2 = 5, n3 = 18}, is ruled out by F3 because it has degree-2 vertices and no vertex of degree ≥ 4. We don't filter it out early, though. It is one of the 67 vectors in Step 3, where its infeasibility is certified along with the rest.

### Step 2: Capping n2 by pair type (Prop 2.5)

Fix a degree-2 vertex x and a 5-round schedule from x. Its broadcast tree is the 25-slot binomial structure (with the root's children in rounds 1 and 2) minus 2 slots. Up to rooted isomorphism there are 66 such trees. They are listed in `enc3.shapes`, and we recounted them independently by brute force over all 2-slot deletions.

For each tree shape and each pair (deg a, deg b), a 0/1 program over the 10 extra edges encodes the necessary conditions: minimum degree 2, F3, and α(v) ≤ deg(v) − 1. The helper variables r and p in `treeilp.py` are continuous, but they can be taken to be 0/1 without loss: when y, h and q are integral, r = min(y, q) and p = max(0, y − h) satisfy every row. Adding the row n2 ≥ cap + 1 makes each program infeasible:

| pair | cap | result |
|---|---|---|
| {3,4} (deg a = 4, deg b = 3) | 11 | infeasible for all 66 shapes. The cap is tight: n2 = 11 is achievable for one shape, the tree in Lu & Zhang's Fig. 1. |
| {4,4} | 12 | infeasible for all 66 shapes |
| {3,5+} (deg a ≥ 5, deg b = 3) | 12 | infeasible for all 66 shapes |

That's 198 programs in total. Each was translated exactly to CNF (`ilp2cnf.py`) and solved with CaDiCaL to get a DRAT proof. drat-trim then converted the proof to LRAT, and cake_lpr, a formally verified LRAT checker, checked it. The exported models and cap rows are in `ilp/p25x/`; historical checker results are in `ilp/p25_results/`. These results are logs; rerun the Step 2 proof generation and checking to independently verify them.

Only these three caps are used later. For {4,5+} and {5+,5+} the computed bound is 13, which is no better than the counting bound n2 ≤ 13 from Step 1, so we drop it.

### Step 3: An integer program over degree vectors

`typeilp_batch.py` works with vertex *types*. A type records a vertex's degree, how many neighbours it has in each degree class, and f8, the number of full2 neighbours of degree ≥ 3. The program imposes:

- F2 for every type;
- for degree-2 vertices, the round-1/round-2 transport condition g(a, 1) + g(b, 2) ≥ 22, with F4 applied to a's round-2 child;
- consistent edge counts between degree classes, counted from both sides, with an even count inside each class;
- at most n_k − 1 neighbours inside a vertex's own class k;
- consistent counts of edges to full2 vertices, again from both sides;
- the caps from Step 2.

There are 67 degree vectors with S ≤ 8. Of these, 59 are infeasible and 8 survive (`survivors.json`).

### Step 4: Splitting by the pair at x

Order the pair types as {3,4} < {4,4} < {3,5+} < {4,5+} < {5+,5+}. Without loss of generality, choose x to be a degree-2 vertex whose pair comes first in this order, and forbid every earlier pair at all degree-2 vertices. That gives 40 (vector, case) programs, and 32 of them are infeasible.

One of the 8 that survive is empty for a simple reason. Case {4,4} for {n4 = 1, n5 = 3, n3 = 7, n2 = 12} needs two distinct degree-4 neighbours, but there is only one degree-4 vertex.

#### Certificates for Steps 3 and 4

Every infeasibility claim in Steps 3 and 4 is certified in exact arithmetic. The checker, `verify_ilp_certs.py`, shares no code with the generator. The supplied models are in `ilp/ilpx/` and the certificates in `ilp/farkas_certs/` and `ilp/bnb_certs/`. The originally recorded output is in `ilp_cert_verification.json`; a fresh run checks all 91 certificates and fails on missing or invalid evidence.

- **82 programs** are already infeasible as linear programs. Each comes with rational Farkas multipliers u, v ≥ 0 such that max over the box of (Aᵀ(u − v))·x < u·lo − v·hi.
- **9 programs** need integrality. Each comes with a branch-and-bound tree of at most 5 nodes, branching x_j ≤ k | x_j ≥ k + 1, and each leaf has its own Farkas certificate. The verifier rebuilds the tree from the leaf paths and checks that the leaves partition the integer box.

The set of certified programs is exactly the set the proof needs to be infeasible: 91 = 59 + 32. We tested the verifier against tampered certificates, with a multiplier dropped or a leaf deleted, and it rejects them. None of these claims relies on HiGHS any more.

### Step 5: SAT at the graph level

For each surviving (vector, case), `deghybrid2.py` builds a formula containing:

- vertex 0 = x, with its broadcast tree fixed to the given shape and no other edges. Its schedule is determined by the tree, so only the other 22 sources need schedule encodings;
- exact degree counts, F3, and the case exclusions, encoded with exact "has a neighbour in degree class k" indicators;
- full binomial-slot schedule encodings for every source that failed in some candidate graph during the search.

All 16 jobs are UNSAT.

The last case, n4 = 5, n3 = 8, n2 = 10 (case {3,4} with the Fig. 1 tree), is split into 448 cubes, each fixing which tree positions hold degree-2 vertices. All 448 are UNSAT. A separate coverage formula, base ∧ ¬cube₁ ∧ … ∧ ¬cube₄₄₈, is also UNSAT, which shows that the cubes cover every possibility.

#### Certificates for Step 5

Every formula is regenerated deterministically from the same construction code (`gen/certify.py` replaces the solver with a clause recorder). It is then solved from scratch with proof logging and checked with drat-trim and cake_lpr. Historical summaries are in `certs/*.summary`. They report the original checks, but are not the raw proof objects. The portable batch driver regenerates and checks the proofs anew.

- Jobs 0–13 are certified directly.
- Jobs 14 (n4 = 4, n5 = 1) and 15 (n4 = 6, n3 = 6) produced single-formula proofs too large to log in memory. Each was split into 64 cubes over the placement of degree-2 vertices, plus a coverage formula, and all 2 × 65 formulas are certified.
- The last case is certified as 448 cubes plus its coverage formula.

`CERT_MANIFEST.json` summarizes the original reported checking counts. The verification driver checks that the 17 graph-job families are present, including all 593 direct, cube, and coverage jobs.

## What you have to trust

- **cake_lpr**, a formally verified LRAT checker, for every UNSAT claim. drat-trim produces the LRAT and checks it too. You don't need to trust CaDiCaL or HiGHS.
- **The integer-program certificate verifier**, using exact `Fraction` arithmetic and explicit branch coverage checks.
- **The exported ILP models, case enumeration, and formula generators.** The certificates prove that *these* formulas are unsatisfiable. That the formulas faithfully encode the mathematics is not certified. It is supported by the validation in the next section.
- **The hand arguments in Steps 0–1**, and the enumeration of tree shapes, which was recounted independently.

## How the generators were validated

**The tree-fixing route on known values** (`validate.py`, with the same base solver and schedule encodings as the proof):

- For n = 10, 11, 12, 13 (4 rounds), it refutes B(n) − 1 and finds a verified graph at B(n) in every case.
- For n = 20 (5 rounds), it finds a graph at B(20) = 26.
- The route is only valid when 1 + 2^(T−1) < n, which rules out n = 17.

**The full pipeline at n = 13** (`gen/pipeline.sh`). n = 13 has the same degree-2 lemma as n = 23 (round-1 neighbour of degree ≥ 4, the other ≥ 3), and B(13) = 18 is a classical result.

- At 17 edges, all 22 degree vectors are refuted.
- At 18 edges, 7 vectors survive and 4 verified graphs are found.
- As an independent cross-check, all 42 degree vectors at 18 edges were run through the original full-SAT encoding (no tree fixing, no type program, with lex symmetry-breaking; `crosscheck.py`). The expected comparison is 4 SAT and 38 UNSAT. The archived `validation/cross13.log` records 4 SAT and 37 UNSAT, one TIMEOUT, and an initial exception; it does not by itself document a completed comparison of all 42 instances.

**An acceptance test** at 33 edges (`accept_test.py`). The degree vector of the real 33-edge graph survives Step 3, and the graph satisfies every Step 5 constraint layer with all 22 source encodings switched on.

**Symmetry-breaking.** The proof itself uses no lex symmetry-breaking. Its only reductions are the without-loss-of-generality choices described above. Lex constraints appear only in the cross-check encoding, and they are sound on all 1,252 graphs with up to 7 vertices (every such graph has a relabelling that satisfies them). We compared runs with and without lex at small n (`validation/sbcompare.log`), and the satisfiable instances agree. For example, at n = 10 with 12 edges, both find a verified graph. We couldn't compare the UNSAT direction at a practical cost: without lex, refuting n = 10 at 11 edges timed out after 900 s, compared with 0.2 s with lex.

## Side result: B(18) ≤ 22

The validation run at n=18 produced a broadcast graph with 22 edges (`B18_22_certificate.json`), whose explicit schedules are verified by the standalone checker. This contradicts Theorem 2 of Bermond, Hell, Liestman and Peters, Sparse Broadcast Graphs (1992, p. 100), which establishes B(18)=23 using the previously reported value B(17)=22.

Suppressing vertex 0 in our construction, as permitted by Lemma 1 of the same paper, yields a 17-vertex broadcast graph with 21 edges. Hence B(17)<=21 and B(18)<=22, refuting both published values and the corresponding entries in OEIS A007192 as of 15-DEC-2026. The original 1980 proof of B(17)=22 by Mitchell and Hedetniemi remains to be examined, TBD.

## Repository layout

- `cert_23_33.json`, `verify_broadcast.py`: constructive certificate and standalone schedule checker.
- `ilp/`, `verify_ilp_certs.py`: exact infeasibility data and verifier.
- `certs/`, `gen/`: graph job specifications, proof generation code, and supplementary discovery scripts.
- `verify_all.py`, `certjob.sh`, `ilpcert.sh`, `check_lrat.sh`: fresh verification drivers.
- `validation/`: historical cross-check logs.

The historical exploratory scripts are retained for transparency; use the documented verification drivers above for verification. Run the lightweight regression tests with `python -m unittest discover -s tests` after installing the Python requirements.

License: see `LICENSE`.
