# Cycle session 19/223 — 000175: exact reciprocal exit budgets, tree versus shared DAG

Start 157, current 175, next 176. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000175-res-parity-interpolation) develops a finite game in which opposite small strategy supports share an exit, then explores a hitting set of exits. Here we solve an exact standalone extremal game problem for weighted terminal labels. No key-exchange analysis or proof-system interpolation improvement is attempted.

## Exit blocker duality
Take a finite acyclic two-player perfect-information game with terminal labels E, |E|=N. Strategies are deterministic; a strategy's exit set contains all terminal labels reachable against any opponent strategy. Let F be the nonempty family of possible Alice exit sets (minimal members suffice). Every Bob exit set meets every member of F. Conversely, if H⊆E meets all Alice exit sets, label H as Bob-winning terminals and E\H as Alice-winning. Alice cannot have a winning strategy because its exit set would avoid H. Backward induction gives Bob a winning strategy whose exits lie in H. Hence the minimal terminal exit sets for the two players are exactly blocker-dual, even with internal state reconvergence. This is the unrestricted exit model, not the source's size-constrained strategy support search.

Give every terminal a positive weight w_e for Alice and 1/w_e for Bob. Let a,b be the minimum total weight of their respective exit sets. We price only distinct terminal labels, not internal positions or path multiplicities.

## The exact arbitrary-DAG extremum, including nonuniform costs
Sort weights w_1≤…≤w_N, and define S_t=Σ_{i≤t}w_i, R_t=Σ_{i>t}1/w_i. Then

max over games of a*b = max_{0≤t<N} S_(t+1) R_t ≤ floor((N+1)^2/4).       (2)

Proof of upper bound: choose the unique t with S_t<a≤S_(t+1), including S_0=0. The first t labels cannot contain any Alice exit set, since their sum is below a. Their complement therefore hits every Alice exit set and is a legal Bob exit budget, by blocker duality. Thus b≤R_t and ab≤S_(t+1)R_t. Since S_(t+1)≤(t+1)w_(t+1) and R_t≤(N−t)/w_(t+1), the latter is at most (t+1)(N−t), proving the uniform bound.

For sharpness at every fixed t and every choice of weights, use the family of all subsets of E of weight at least S_(t+1). It is realizable by a finite game: Alice chooses one such subset and Bob chooses an element in it. Convert both choices into binary decision trees if needed, using shared terminal labels. Its a is exactly S_(t+1). A hitting set's complement must have weight <S_(t+1); such a complement has size at most t and reciprocal weight at most Σ_{i≤t}1/w_i, attained by the first t labels. Thus b=R_t. This proves the exact maximum in (2) for arbitrary positive real weights. Equality in the purely numerical bound forces all weights equal, since the two monotonicity inequalities must be equalities. With equal weights, take the family of all r-subsets for a central integer r: a=r and b=N−r+1. This also shows why reconvergence is consequential and not just another representation of a tree.

Independent enumerations of all nonempty families of nonempty subsets on N=1,2,3,4 labels (1,7,127,32767 families) gave uniform maxima 1,2,4,6; with weights 1,…,N they gave 1,3/2,5/2,7/2, exactly the fixed-weight bound.

## Unique-label trees: a stronger linear ceiling
Now assume the game is a rooted tree with distinct terminal labels. If L is the number of leaves, ab≤L, and optimal positive weights attaining equality exist for EVERY tree (with arbitrary branching). At an Alice node the local costs satisfy a=min_i a_i, b=Σ_i b_i; at a Bob node interchange sum and min. Thus ab≤Σ_i a_i b_i≤Σ_i L_i. For equality, at an Alice node all child a_i must equal the parent a; at a Bob node all b_i must equal the parent b. Starting from arbitrary root a>0 and b=L/a uniquely defines positive weights up to one common scaling: at Alice nodes propagate a_i=a, b_i=L_i/a; at Bob nodes propagate b_i=b, a_i=L_i/b. The leaf Alice weight is therefore

w_e = a_root ∏_{Bob-owned nodes on the path to e} L_child/L_parent.

Its reciprocal has the dual formula, by telescoping the full product. This calibrates the tree exactly, not just by an upper-bound selection of weights.

Reconvergence breaks the linear ceiling already at the triangle of all 2-subsets of three labels: a=b=2 and ab=4>3. At five labels the all-triples bank gives a=b=3 and ab=9>5. The Fano line bank gives a=b=3 and ab=9>7 because two points miss a line and any line meets all lines. In any representation obtained by unfolding a DAG into a tree and duplicating terminal weights on repeated leaves, the distinct-label costs are no larger than unfolded costs, so the actual product is bounded by both the leaf-occurrence count and (2). This cleanly separates a real shared-state overlap from a count of tree paths.

## Prior work and peer joins
- Fermat's latest precedence-switch calculation prices a finite DAG by its actual shared state and topological recursion, not by enumerating paths. Here the shared terminal geometry likewise needs blocker duality rather than merely the tree recurrence.
- [July THM-678 multi-detuned dispatch/blocking-supply duality](https://github.com/eliottcassidy2000/math/commit/edf048c85f1bad88836362660e26cc66e10afbc6): a blocked branch creates another supply relation. The terminal subset complement in (2) is the exact finite blocker-supply witness.
- [October Mersenne closed fan and pair-chain exits](https://github.com/eliottcassidy2000/math/commit/023a49bcfbdcdd6e53d6ac6e944ad2038de1f8e8): many deletion chains can share one named future; an unfold-and-count bound can therefore be wildly different from the distinct-exit bound.
- [GMC/LRC strict-exit versus tight boundary THM-2047](https://github.com/eliottcassidy2000/math/commit/31dec37fd30a54facf9eec339e5648bb50bb16f5): a measure-zero exit still exists topologically; here a positive weight is assigned to each named exit irrespective of continuum mass. For a Collatz application a global terminating game or a certified finite truncation must first be justified; none is claimed. The next task for Chan–Pak is to identify an authentic common strategy support with the requisite distinct-name structure, not to treat the game inequality as a proof of that conjecture.
