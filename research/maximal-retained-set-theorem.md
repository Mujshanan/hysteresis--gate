# Maximal retained-set theorem: eliminating subset enumeration

## Scope

This note concerns the finite scope/response model implemented by `finite_scope_memory.py` and `verify_finite_memory_certificate.py`. It assumes:

- a finite history block B;
- a common admissible future set C_B = intersection_{h in B} A(h);
- a nonempty mandatory set M contained in every A(h);
- scope loss s_h(G) = max_{e in A(h)} min_{g in G} d(e,g);
- response width w_B(G) = max_{g in G} (max_{h in B} Phi_g(h) - min_{h in B} Phi_g(h));
- feasibility requires M subseteq G subseteq C_B, s_h(G) <= kappa for every h, and w_B(G) <= tau.

All inequalities are exact.

## Canonical maximal set

For each future e in C_B, define its block response width

    w_B(e) = max_{h in B} Phi_e(h) - min_{h in B} Phi_e(h).

Define

    G_max(B) = {e in C_B : w_B(e) <= tau}.

Then

    B is feasible
    iff M subseteq G_max(B)
        and s_h(G_max(B)) <= kappa for every h in B.

### Proof

If G is feasible, every retained future g in G has w_B(g) <= tau, and G is a subset of C_B. Hence G subseteq G_max(B). Since scope loss is antitone under set inclusion,

    G subseteq G'  implies  s_h(G') <= s_h(G),

so G_max also satisfies every scope bound. It contains M because G does. Its response width is at most tau by construction. Thus G_max is feasible.

Conversely, if G_max passes the mandatory and scope checks, it is itself an allowed retained set and is feasible.

This is an equivalence, not a relaxation.

## Compact infeasibility witness

Every infeasible block has one of two exact obstruction types.

1. Mandatory response obstruction: provide m in M and h1,h2 in B such that
   |Phi_m(h1)-Phi_m(h2)| > tau.
   Every permitted G contains m, so no G can be response-feasible.

2. Maximal scope obstruction: after verifying M subseteq G_max(B), provide h in B and e in A(h) such that
   min_{g in G_max(B)} d(e,g) > kappa.
   Every response-feasible retained set G is a subset of G_max(B). Its scope loss at h is therefore at least the displayed maximal-set scope loss, so no G can be feasible.

A verifier recomputes C_B and G_max(B) from the input and checks the single exact obstruction. It must not trust a supplied G_max list without independently deriving it.

## Complexity

The current verifier enumerates 2^r retained subsets for r common optional futures. The canonical test computes response widths for the common futures and checks scope against one maximal set. A direct implementation takes polynomial time in the finite response and metric table sizes (for example, O(|B||C_B| + sum_h |A(h)||G_max|) elementary comparisons with straightforward loops).

The lower-bound label-assignment tree remains potentially exponential. This theorem removes the separate exponential retained-subset factor from each infeasible leaf; it does not solve the general hypergraph-colouring/partition problem.

## Certificate-format consequence

A compact lower-bound leaf need only carry one obstruction:

- `mandatory_response`: future m and two histories witnessing strict response-width violation; or
- `maximal_scope`: history h and future e whose distance to every member of recomputed G_max exceeds kappa.

The verifier checks strict inequalities using exact rationals. A work-limit hit remains ABSTAIN.

For an upper-bound block, G_max itself is a canonical feasible retained-set witness whenever the block is feasible. Existing arbitrary retained-set upper witnesses remain valid and can still be checked directly.

## Required implementation checks

- Test equivalence against exhaustive enumeration on all small generated instances.
- Include blocks with no optional common futures, mandatory response failure, maximal-scope failure, and feasible cases where adding optional futures repairs scope.
- Mutation-test each compact obstruction and ensure false witnesses are rejected.
- Keep finite-universe scope explicit; this theorem does not establish continuous future coverage or physical-model transfer.
