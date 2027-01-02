# Portable lower-bound certificates for finite safe-memory labels

## Purpose and scope

The finite scope/response solver currently returns a feasible partition and retained set for each block, while minimum-label optimality depends on exhaustive search. This note specifies a portable certificate format that separates the upper-bound witness from a checkable lower-bound refutation.

The construction applies only to a declared finite history/future universe with exact rational metric and response data. It does not prove coverage of a continuous history domain or physical model.

## 1. Upper-bound witness

For a claimed label count M, provide:
- a partition H1,...,HM of the declared history IDs;
- one retained future set Gj for each nonempty block Hj.

A deterministic verifier checks, using exact rational arithmetic:
1. the blocks are pairwise disjoint and cover every history exactly once;
2. every mandatory future belongs to Gj;
3. Gj is a subset of the common admissible set for Hj;
4. for every h in Hj, d_H(A(h),Gj) <= kappa;
5. for every retained future e in Gj, the response range across Hj is at most tau.

This proves M* <= M. It does not prove minimality.

## 2. Lower-bound target

To prove that M labels are necessary, it is enough to refute every partition into at most M-1 feasible blocks. A convenient exhaustive proof object is a decision tree over partial label assignments.

Let k=M-1. The root has the empty assignment. At an internal node, choose one not-yet-assigned history h, and create exactly k children, one for each label 0,...,k-1, assigning h that label. The order of selected histories may be fixed globally (for example, the input order) or recorded in each node and checked for consistency.

A node may be a terminal refutation leaf only if at least one label class in its partial assignment is already an infeasible history block. Feasibility is hereditary, so no extension of that partial assignment can become a feasible k-label partition.

Every non-leaf node must branch over every label. A verifier rejects a missing, duplicated, or out-of-range branch. A branch is not allowed to terminate merely because a search limit was reached.

## 3. Portable block-infeasibility witness

For a leaf's selected monochromatic block B, the certificate includes a rejection record for every possible retained set G satisfying
- mandatory futures are a subset of G; and
- G is a subset of the common admissible futures of B.

The verifier independently enumerates this finite family in a canonical order and requires exactly one record for each candidate G. Each record identifies at least one exact failed condition:
- scope failure: a named h in B with d_H(A(h),G) > kappa; or
- response failure: a named e in G and pair h,h' in B with absolute response difference > tau.

A candidate G that is not a subset of the block's common admissible set is not in the enumerated family; mandatory inclusion is enforced when constructing the family. The mandatory set is assumed nonempty and admitted by every singleton history, as required by the input model. The verifier should still reject malformed inputs explicitly.

The verifier checks every inequality exactly. It also checks that no candidate retained set is omitted or duplicated. Thus each leaf proves that its block is infeasible, without trusting the solver's hyperedge extraction or its retained-set search.

## 4. Soundness and completeness

Soundness. Every leaf contains a monochromatic block B and a complete rejection record for every permitted G, so B is infeasible. Since feasibility is hereditary, every full assignment extending that leaf is invalid. Internal nodes enumerate all k labels for the selected history. By induction from leaves to root, every k-label assignment is refuted. Therefore no safe partition into at most k blocks exists, and M* >= k+1=M.

Together with the upper-bound witness, this proves M*=M.

Completeness. If no feasible partition into k labels exists, a finite exhaustive assignment tree can be built by branching on each unassigned history. Every complete assignment has an infeasible monochromatic block; prune at the first partial node where such a block appears and attach its complete retained-set rejection table. The resulting finite tree satisfies the format. This establishes existence, not compactness: the certificate can be exponentially large.

## 5. Verifier requirements

A standalone verifier should:
- parse only exact integers and rational strings; reject JSON floating-point numbers;
- validate the supplied future metric and all response/admissibility tables;
- derive the candidate retained-set family itself rather than trust a supplied list;
- verify each block rejection table is complete and every named violation is strict and exact;
- verify the decision tree covers every legal label choice exactly once;
- reject malformed leaves, incomplete branches, duplicated history assignments, and resource-limit exhaustion;
- return ABSTAIN on verifier resource exhaustion, never interpret it as a lower-bound proof.

The verifier should not need to run the optimization solver or trust its internal caches.

## 6. Cost and next implementation step

The proof tree may be large. A practical generator can reuse the solver's exact search, but the emitted object must be checked by a separate small verifier. Later compression options include DAG sharing of identical residual states, canonical color symmetry breaking with a formally specified branch rule, or SAT/DRAT certificates for a graph/hypergraph encoding. Those are optimizations, not part of the initial trusted format.

Recommended first implementation:
1. add a deterministic JSON schema for upper witnesses, tree nodes, and leaf rejection tables;
2. implement a verifier that derives every candidate G and checks the table;
3. add a tiny three-history fixture with a complete one-label refutation;
4. mutate the fixture by deleting a branch, deleting a retained-set rejection, or falsifying a strict inequality; each mutation must be rejected;
5. only then add a certificate generator to the solver.

Until this verifier exists and is independently replayed, the general finite solver's minimum-label claim remains supported by exact exhaustive search, not by a portable lower-bound certificate.

## 7. Boundary case M = 1

The decision-tree construction assumes k=M-1 is positive. Handle M=1 separately: because the declared history universe is nonempty, every partition requires at least one nonempty block, so M* >= 1 without a refutation tree. The upper-bound witness with one feasible block then proves M*=1. A verifier must reject M=0 and must not attempt to construct a zero-branch tree.

For M >= 2, k >= 1 and the full k-way branching construction above applies.

## 8. Initial verifier implementation and fixture

The first independent verifier is now implemented at `verify_finite_memory_certificate.py`. It reads the problem instance, a feasible upper-bound partition, and (for M>=2) a lower-bound assignment tree. It independently validates the metric and exact rational data, checks the upper witness, derives every candidate retained set for each refutation leaf, and checks one strict scope or response rejection for every candidate. It does not call the optimization solver or consume its hyperedge list.

The fixture `examples/three_history_optimality_certificate.json` proves the three-history example has exactly two labels:
- the upper witness uses blocks {h1,h2} retaining {m,a}, and {h3} retaining {m,b,c};
- the one-label tree assigns h1,h2,h3 to the only label;
- the final block has the sole candidate retained set {m}, rejected by the exact scope value 2 > kappa=1.

The verifier has regression tests for valid replay, missing branch, missing retained-set rejection, false strict inequality, noncanonical branch order, invalid upper partition, the M=1 base case, float rejection, and resource-limit abstention. Verification work limits return ABSTAIN rather than a false lower-bound conclusion.

This is an initial executable implementation and tiny fixture, not yet an independently observed successful CI replay. The next acceptance gate is that the repository's exact-rational test workflow passes on the new head, followed by mutation testing and review of the verifier's trusted code surface.

### Current CI observation

On commit `e8e63ee59a59f16721948883c5705690411c9de3`, workflow run `53265149767` executed the expanded test suite. The `python-tests`, `regime-event-certification`, and `event-derivative-certification` jobs passed. At the time of this update, `krawczyk-certification` was still running; no conclusion is claimed for that job. The Python test job therefore provides an automated replay of all 26 unit tests, including the nine new verifier tests.

### Completed CI result

The same workflow run `53265149767` subsequently completed successfully on code head `e8e63ee59a59f16721948883c5705690411c9de3). All four jobs passed, including `krawczyk-certification`. The repository-wide Python test job reports **53 tests passed**; the two finite-memory test modules contribute 26 of those (17 solver and 9 verifier tests). This is the first confirmed automated replay of the independent verifier fixture on the PR branch. Later documentation-only commits are not covered by that exact-head run.

## 9. Certificate generator

The companion generator is now implemented at `generate_finite_memory_certificate.py`. It calls the exact finite solver to propose the minimum label count and upper-bound blocks, then recursively enumerates every assignment of M-1 labels in canonical history order. At each partial node it prunes only when a monochromatic block is already infeasible. For each such leaf it enumerates every candidate retained set and emits an exact scope or response rejection witness.

The generator's output status is deliberately `GENERATED_UNVERIFIED`. It must be passed to the independent verifier; solver output is not trusted as a proof. Generator tree-node and total leaf-candidate limits produce ABSTAIN.

Regression tests:
- generate the three-history certificate and replay it through the independent verifier;
- require deterministic output across repeated runs;
- require tree-limit exhaustion to raise ABSTAIN-worthy `GenerationLimitExceeded`;
- verify the M=1 base case emits no zero-label tree.

The generated tree may be exponential. The verifier remains the proof boundary. The generator has been added to the repository, but its new tests await the next Actions run.

### Generator test replay

On current head `abadae55db678974f934b0e4ed8cf3675587e013`, workflow run `53265396998` has passed `python-tests`, `regime-event-certification`, and `event-derivative-certification`; `krawczyk-certification` remains in progress. The Python job reports **57 repository-wide tests passed**, including all four new generator tests. The earlier code head `e8e63ee59a59f16721948883c5705690411c9de3` passed all four jobs, including Krawczyk certification.

### Expanded generator regression result

On code head `fd267dde76b71b49b0d6656a6ea8c2db4b2673f4`, workflow run `53265542448` reports **59 repository-wide Python tests passed**. The finite-memory components now contribute 32 tests: 17 solver, 9 verifier, and 6 generator. The added generator cases exercise a three-label instance (complete two-label assignment tree) and a response-width rejection witness, in addition to scope rejection and mutation/resource-limit checks. The other three certification jobs were still running at the time of this observation.

### Completed expanded CI result

Workflow run `53265542448` on code head `fd267dde76b71b49b0d6656a6ea8c2db4b2673f4` has now completed successfully: all four jobs passed, including Krawczyk certification. The Python job reports 59 tests passed. This is the confirmed all-green run covering the multi-label tree and response-rejection generator tests.

## 10. Aggregate verifier work budget and adversarial regression

A verifier audit found that the retained-set candidate limit was enforced independently at each infeasible leaf. A large tree could therefore multiply the nominal candidate budget across many leaves. The verifier now enforces both:
- a per-leaf retained-set candidate cap (CLI option --max-candidates, default 1,000,000); and
- an aggregate retained-set record cap across the entire refutation tree (CLI option --max-total-candidates, default 2,000,000).

The replay result reports refutation_candidate_records alongside the tree-node count. Exceeding either budget returns ABSTAIN; it cannot be interpreted as a lower-bound proof.

A new adversarial regression constructs a three-history, two-label refutation tree with six infeasible leaves. It checks that all six leaf candidate records are counted and that an aggregate limit of five causes work-limit abstention. The existing fixture remains the exact two-label finite-universe example.

The change is on branch research/certified-forgetting-memory-core-2027-01-02, latest commit 1aa70ecd0dcac36afe6a6b24d696187b757dd2f3. The added test and verifier change have not yet been observed in a successful CI run. No new CI run was returned for this head at the time of this note. Do not describe the expanded verifier as CI-validated until a workflow run covers this exact code head.

### Remaining verifier audit

- Run the new aggregate-budget test and the complete repository suite on the exact head.
- Add malformed JSON-type mutations (unhashable IDs/list members, wrong object/list shapes) and ensure the public CLI consistently returns REJECTED rather than traceback.
- Review the verifier's trusted implementation independently, especially cubic metric validation and candidate-list materialization.
- Measure tree-node and candidate-record growth on nontrivial finite instances. Do not extrapolate from the three-history fixtures.


### Malformed-structure rejection tests

The verifier now validates identifier element types before applying set/deduplication operations. This ensures malformed JSON values such as nested lists in mandatory-future IDs, admissibility lists, or upper-bound history lists are rejected as invalid certificates rather than leaking a raw Python TypeError from those operations.

Three adversarial tests cover those cases. Latest code head is `3bce423c68d041549f68d77de855ba51d6396dba`. No workflow run was returned for this head, so these tests remain unverified by CI. The aggregate candidate-budget test and these parser tests must be included in the next complete replay.


## 11. Restricted-growth refutation trees (label-symmetry reduction)

A further proof-tree audit identified avoidable duplication: the previous tree enumerated all k=M-1 labeled choices at every history, even though renaming labels leaves feasibility unchanged. The generator and verifier now support a symmetry-reduced tree using restricted-growth assignments.

For a partial assignment whose used labels are 0,...,r-1, the next history may receive only one of 0,...,min(k-1,r). Thus the first history is forced to label 0; a new label can be introduced only in first-appearance order. Every unlabeled partition into at most k blocks has exactly one such canonical encoding. Since the obstruction predicate depends only on the monochromatic blocks, refuting every restricted-growth assignment is equivalent to refuting every ordinary k-label assignment.

The verifier preserves compatibility with older fully labeled trees (the default when the metadata is absent) and checks the exact permitted child-key set for restricted-growth trees. Generator output marks the root with label_symmetry = restricted-growth.

Let S(d,j) denote a Stirling number of the second kind. At depth d, the unpruned symmetry-reduced tree has at most sum_{j=0}^{min(k,d)} S(d,j) nodes; the leaf count is sum_{j=1}^{min(k,n)} S(n,j). The old fully labeled tree has k^d nodes at depth d. These are structural worst-case counts, not measured benchmark results. Early infeasible-block pruning can reduce either tree further.

Regression coverage now asserts the restricted-growth metadata, forced first label, and rejection of an extra unused root label. Latest code head after this change is  f5d54678a615f0bf2a7b0351f55a0c6c7ef4de2f; the tests and verifier changes are not yet covered by a returned CI run. The finite optimality claim remains exactly the same; only the completeness proof tree representation is smaller.


### CI checkpoint for aggregate budget, malformed inputs, and symmetry reduction

Workflow run 53266544049 is executing the PR merge head that includes code head f5d54678a615f0bf2a7b0351f55a0c6c7ef4de2f. The Python job completed successfully with **64 tests passed**; this includes the aggregate candidate-budget test, three malformed-identifier tests, and the restricted-growth tree tests. Event-derivative and regime-event certification jobs also passed. Krawczyk certification remains in progress, so the workflow is not yet all-green.
