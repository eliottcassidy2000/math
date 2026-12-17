# One ordinary unweighted tournament per scale encodes Dirichlet GRH

Earlier maps use [phase-marked tree/forest polynomials](https://github.com/eliottcassidy2000/math/blob/main/research/dirichlet_grh_phase_marked_tournament_forests.md), [marked singular modes of unweighted boards](https://github.com/eliottcassidy2000/math/blob/main/research/dirichlet_grh_unweighted_tournament_singular_quotients_20261212.md), or [a 17-vertex weighted test](https://github.com/eliottcassidy2000/math/blob/main/research/rh-seventeen-vertex-tournament-comparator-two-local-rails.md). Here the final read needs **no labels, no phase weights, and no marked modes**: it is one cyclic-triangle count on one explicit ordinary tournament at each integer X. The input arithmetic is still doing work, and no GRH bound is proved.

## Integer quadratic energy by local switches in a cyclic board

Given any vector of integers d=(d_1,…,d_g), choose m≥2g+max |d_a|+1. Start from the regular cyclic tournament on N=2m+1 vertices, with i→j iff j−i mod N belongs to {1,…,m}. Reserve disjoint pairs u_a=a−1, v_a=m+a−1. For a plus sign on d_a, reverse |d_a| separate directed 2-paths v_a→w→u_a through non-anchor vertices, reversing both arcs on each path. For a minus sign use paths u_a→w→v_a. For vertices distance m there are m paths of the first type and m−1 of the second before excluding other anchors, so the required paths exist. Take the least available w's for a deterministic construction. Paths for different pairs can share intermediates but **not arcs**: their anchors are disjoint and intermediates avoid all anchors. Each intermediary has unchanged score. The two anchor scores become m±d_a.

If d_i(T) are the outdegrees of any tournament of this order, its number of cyclic triples is binom(N,3)−Σ_i binom(d_i(T),2), since each transitive triple has exactly one source. Consequently the constructed ordinary tournament T(d) satisfies
```
N(N²−1)/24 − C₃(T(d)) = Σ_a d_a².
```
The left is an isomorphism invariant. Choosing m=2g+max |d_a|+1 uses O(g+max |d_a|) vertices. A deterministic larger choice depending only on X,g also works below. This is the equality after the switches, not a claim that individual cyclic triples or other subgraph counts survive.

## One stream contains every conductor

For integer X large, put k_X=max(1,floor(log log X)), Q_X=lcm(1,…,k_X), and g_X=φ(Q_X). This modulus absorbs every fixed q eventually, and Q_X=X^o(1), even by bounding the lcm by k_X!. For each unit residue a mod Q_X use
```
d_a(X)=π(X;Q_X,a)−b_X,
|b_X − Li(X)/g_X| ≤ 1,     Li(X)=∫₂^X dt/log t.
```
Choose b_X by certified rational approximation to within one (an exact floor-comparison oracle is unnecessary). Let T_X=T(d(X)), N_X=|V(T_X)|, and let Δ_X=N_X(N_X²−1)/24−C₃(T_X). The board construction takes as input ordinary consecutive prime counts, not zeros of any L-function.

**Dirichlet GRH, including RH for ζ, is equivalent to**
```
for every ε>0, Δ_X = O_ε(X^(1+ε)).
```
In fact if Θ is the supremum of the real parts of nontrivial Dirichlet L-zeros, over primitive characters including conductor one, then
```
limsup_X log(1+Δ_X)/log X = 2Θ.
```

**Upper bound.** For Θ<1 the standard truncated character explicit formula gives, for every ε>0 and q=X^o(1), the uniform per-residue bound O_ε(X^(Θ+ε)) for the prime counting error; use the uniform log(qX) factors in the [explicit formula for Dirichlet progressions](https://academic.oup.com/qjmath/article/74/4/1505/7240642) and bound x^β by x^Θ in the zero sum. For a fixed Θ<1, the functional equations give β≥1−Θ, so the factors 1/ρ at small ordinates are harmless. Partial summation and removing prime powers cost at most X^(1/2+ε). For Θ=1 the trivial counting bound suffices. Square and sum g_X=X^o(1) entries.

**Lower bound and converse.** Fix q and b coprime to q. Once q divides Q_X, its unit class has r=φ(Q_X)/φ(q) lifts among the units mod Q_X. The only omitted primes divide Q_X (at most k_X of them). Summing the d_a over these lifts and applying Cauchy–Schwarz gives
```
|π(X;q,b)−Li(X)/φ(q)| ≤ √(r Δ_X)+r+k_X .
```
This is why the unit-projection map is part of the construction even though the final board loses all labels. An exponent E for Δ_X bounds each fixed progression error by X^(E/2+ε), with the explicit O(X^o(1)) additive error above. Orthogonality and partial summation now give the corresponding Chebyshev error for each fixed primitive character. For the converse via the *prime* rather than prime-power Mellin transform when E/2<1/2, it is enough to establish the lower bound at or above 1/2: any zero with β>1/2 forces E/2≥β by the meromorphic pole of −L'/L, after adding prime powers in O(X^(1/2+ε)). The q=1 projection also prevents E<1 by a direct prime-square obstruction. Otherwise partial summation would give θ(x)−x=O(x^b) for some b<1/2, so P(s)=Σ_p (log p)p^(−s) would continue across 1/2 after separating its pole at 1. But for real s>1/2, meromorphic continuation of −ζ′/ζ(s)=P(s)+P(2s)+Σ_(j≥3)P(js) then gives a contradiction as s↓1/2: P(2s) has a pole, the terms j≥3 are uniformly bounded, and ζ(1/2)≠0 by the alternating eta series. Passing from integers to real x changes Li by O(1) and does not affect this argument. Reflection of zeros proves the stated GRH equivalence. The Mellin necessity above can also be checked directly by integrating the Chebyshev error after subtracting the principal simple pole.

## Distinct archive lines, and how the source is used

- [Triangle-invisible score compiler](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/grh_triangle_invisible_score_compiler_20261203/README.md) deliberately preserves the quadratic score moment to hide a cubic signal. Here the same two-edge transfers *expose* the quadratic energy by an opposite-score pair, starting from a regular cyclic tournament.
- [Cayley multiradius pencil](https://github.com/eliottcassidy2000/math/blob/main/research/grh-cayley-tournament-multiradius-pencil-and-multiplicity.md) keeps enough phase to recover individual hypothetical off-line poles. The present one-scalar board throws that information away deliberately; it detects only the largest real-part exponent, sufficient for the family criterion but not for location or multiplicities.
- [Centered prime-knot tail and Dedekind forests](https://github.com/eliottcassidy2000/math/blob/main/research/grh_centered_prime_knot_tail_frobenius_permutation_forests.md) retain explicit density centering before contracting. Here the Li center and the exact unit-fiber projection do that work. No Artin or automorphic GRH beyond Dirichlet is asserted.
- The attached *Primitive Recursive Schanuel* preprint from the [seminar post](https://app.slack.com/archives/C0CR5PHT4LR/p1797538427426909) motivates keeping a single simultaneously registered state rather than separate incompatible tests. No theorem of that preprint is assumed: approximate arithmetic centering suffices, and no rounding across an unproved exact equality is needed.
