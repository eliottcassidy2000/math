# Full-path aliases require arbitrarily many extra adaptive pair probes

**Proved in abstract finite carrier model.** Extends [Cauchy's four-mark full temporal alias](https://github.com/eliottcassidy2000/math/blob/498c875e0f0e7323be78144d7421292f5e571618/research/cauchy-erdos25-four-mark-full-temporal-alias-hypergraph.md).

For k>=2 take n=2(k+1) marks. Compare G=C_n and H=two disjoint C_(k+1), independently uniformly relabeled. Both are 2-regular with n edges and girth>k. Assign probability c=1/(2^n-1) to every nonempty hit-set atom, d=1. Its union function is U0(S)=c(2^n-2^(n-|S|)). Add ε=c/2^(n+1) to U0(S) only when |S|=2 and S is an edge of the target graph. To realize this, set F(A)=1-U([n] minus A), and invert by mass(T)=sum_{A subset T}(-1)^(|T|-|A|) F(A). Every atom changes by at most 2^n ε<c; F(empty)=0 and F([n])=1 ensure normalization. Hence all nonempty atoms remain positive, and the encoded graph is recoverable from the named pair masses.

The full anonymous path sees a uniformly chosen maximal Boolean flag independent of the ordered uniform mark times. All masses along a flag are deterministic by rank except at rank two, where high occurs with identical probability n/binom(n,2) in both graphs. So the entire anonymous temporal laws coincide.

## No k adaptive pair probes distinguish the two distributions

For every test graph F with at most k edges, its count of injective homomorphisms into either target agrees. More generally, this holds for any two d-regular n-vertex graphs of girth>k. If F contains a cycle, its injective count is zero in both. If F is a forest, its unrestricted hom count is n^(components)d^(edges), by choosing each root and each next child. Partition these maps by their equality relation among domain vertices. Each nontrivial partition contributes injective maps of a quotient graph with fewer vertices and at most k distinct edges; loops give zero. Induction on vertex count handles forest quotients, and cyclic quotients have injective count zero. Subtraction gives the common injective count for F.

For any prescribed all-high pair tests, their probability under uniform hidden relabeling is the corresponding injective hom count divided by (n)_v, with v the number of named vertices used. High/low tests follow by inclusion-exclusion on the low constraints. Therefore any fixed list of <=k pair reads has the same law. Each transcript of a deterministic adaptive rule is precisely such a list and specified answers, hence the same probability; randomized rules average these. A separate independent anonymous path observation cannot help, since its distribution is relabel-invariant and identical.

At k+1 queries test the edges of a named (k+1)-cycle. All-high has probability zero for G and 4(k+1)/(n)_(k+1)>0 for H: two possible components, (k+1) starts in each, two directions. This is the exact first order that distinguishes the two distributions, not certain identification from one run. For k=2 this is C6 versus two triangles. The entire temporal alias persists.

## Three archival bridges
- [Fermat square-torus odd-girth spectral factor](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/05-knowledge/results/fermat_square_torus_odd_girth_spectral_factor_and_leg_cutoff_20261209.md) distinguishes local radius from the first globally closing winding. Here the first revealing query is exactly the first cycle that can close.
- [Regular tournament weighted-girth query budgets](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/05-knowledge/results/regular_tournament_fault_tolerant_weighted_girth_query_budgets_20261211.md) charges hidden score-preserving changes only when a complete cycle is sampled; here forests cannot detect the hidden graph.
- [TT adaptive mask delta system](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/research/tt-adaptive-mask-query-budgets-delta-system.md) distinguishes bounded transcript budgets from unrestricted recovery. Here every adaptive transcript up to k has exactly the same probability even though the laws are nonisomorphic.

This prices named pair queries under a uniformly hidden relabeling. No arithmetic CRT realization, delayed-hit joint limit, or unrestricted arbitrary subset-query lower bound is claimed.
