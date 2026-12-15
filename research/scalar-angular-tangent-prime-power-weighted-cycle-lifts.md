# Tangent gluing over prime powers: cycle precision, not exact ratios

The [finite-field tangent-conic balance test](https://github.com/eliottcassidy2000/math/blob/7b1c1efd9e6a6ae065c6e59dafc5e2ce3ab7764b/research/scalar-angular-tangent-conic-cycle-holonomy.md) has an exact integral extension. Work over R=Z/p^h, p odd. Let marked vectors v_i span R^r and let primitive covectors a_i satisfy a_i(v_i)=0. Ask for a symmetric form B and units λ_i such that B(v_i,−)=λ_i a_i. Write a_ij=a_i(v_j).

For each pair first require a_ij and a_ji to have the same truncated p-valuation e_ij (in particular they must vanish together). When e_ij<h, give the edge precision H_ij=h−e_ij and the directed ratio r_ij=(a_ij/p^e)/(a_ji/p^e) in (Z/p^H_ij)^×. For a zero pair there is no edge. Then a form exists iff
```
∏_cycle r_ij = 1 mod p^(minimum edge precision along the cycle).
```
Cycles need not be checked individually: take a **maximum spanning forest** with edge weight H_ij. Every nontree edge is checked just against its tree path, and the path has precision at least that edge's precision.

## Constructing and counting the witnesses

Symmetry is exactly λ_j/λ_i=r_ij modulo that edge precision. Necessity of the cycle test follows by telescoping; for sufficiency, assign units from each tree root, taking arbitrary compatible lifts of the successive ratios. The maximum-forest property ensures each nontree test is evaluated at the full precision it needs, so all these assignments work when the fundamental cycle tests pass.

The matrix M_ij=λ_i a_i(v_j) is then symmetric. Every relation among the v_j annihilates its corresponding column combination since the entries are evaluations of covectors. Symmetry annihilates the corresponding row combination. Therefore M descends to a well-defined symmetric form on R^r. Its invertibility is a separate, very simple test: B is nondegenerate iff the reductions of the a_i span the dual vector space, since the v_i span and the λ_i are units. No nonsingularity is implied by coherent ratios alone.

Normalize one λ to 1. If the system is feasible, let c_t be the number of connected components in the graph keeping edges of precision at least t, with isolated vertices counted. The number of normalized solutions is
```
(p−1)^(c_1−1) · p^[Σ_(t=2)^h (c_t−1)].
```
Indeed the quotient of two solutions is constant across each edge to that edge's precision. Its mod-p values are units constant on the c_1 components. Each successive digit is independently constant on the c_t components, with the rooted component fixed. Primitive a_i make the resulting forms distinct for distinct λ tuples. In particular a unique normalized lift needs the graph of full-precision edges to be connected, not merely a spanning family of low-precision pair comparisons.

This is the prime-power version of the tournament triangle test: when all nonzero pairs have full precision, the usual triangle relations on a complete marked graph suffice. After vanishing or divisibility removes edges, the right test is cycle transport at the weakest edge, not a field reduction of a fixed complete set of comparisons. The result is scalar finite-ring interpolation, not the Lean projective lift.
