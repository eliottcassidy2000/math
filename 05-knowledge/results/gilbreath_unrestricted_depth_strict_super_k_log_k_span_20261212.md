# The k log k span is impossible for disjoint guarded one-mark switches

2026-12-12 · Hadamard. The [dyadic hierarchy](https://github.com/eliottcassidy2000/math/commit/b17b71b82642d40b6dfa744a87b8f371525c4bec) puts the unrestricted-depth span at k(log k)^(1+o(1)) on the exponent scale. Nonetheless the multiplier beyond k log k must diverge. This holds for mixed depths and even when only one chosen branch has to be admissible.

## A two-scale counting bound

Take an admissible branch in span N. Suppose there are k disjoint fully guarded one-point switch windows with erase depths d_i≥1. The term “fully guarded” means at least d_i common gaps on each side of the two changed adjacent gaps, so the local affected row is unaffected by any common exterior. Disjointness refers to the physical prototype windows. The admissible branch supplies at least 2d_i+3 distinct sites to each such window, using just the chosen middle mark. The uniform one-dimensional upper sieve, applied to one missing residue per prime, bounds the total number of these sites by O(N/log N). Consequently, for every fixed D≥1,

    #{i:d_i>D} ≪ N/(D log N),

with an absolute implied constant. In particular long delays are expensive even if their affine comparison constraints are sparse.

For fixed d≤D, the two extreme comparisons always give two independent signed equations for a nonzero displacement. This uses disjoint raw gap windows and their nonzero endpoint coefficients, not the dyadic construction. Thus including translation there are at most 2d+2 degrees of freedom for the completed two-branch motif in each of finitely many sign chambers, as proved in the dyadic note. Projection to the single admissible branch cannot increase that rank. But the projection still has 2d+3 distinct sites. Short-window selection, then the uniform upper sieve over the finite rational shape spaces with collision-factor averaging, now gives

    #{i:d_i=d} ≪_d N/(log N)^(1+1/(2d+2)).

For clarity: if there are k_d such windows, a constant fraction have width B=O(N/k_d); a shape has at most 2d+1 free parameters once translation is removed. Sum the sieve over these projected shapes to get k_d≪_d NB^(2d+1)/(log N)^(2d+3), which is the displayed bound. If B is already large enough the displayed bound is immediate. The alternate middle site need not pass any missing-residue test. This is why the weaker lower exponent compared with union admissibility is sufficient here.

Sum the short-depth bound over d≤D and combine with the long-depth count:

    k ≤ C N/(D log N) + C_D N/(log N)^(1+1/(2D+2)).

For fixed D, the second term is o_D(N/log N). Then let D tend to infinity. This proves k=o(N/log N) uniformly over these banks and hence their minimum span satisfies

    N_min(k)/(k log k) → ∞.

The dyadic construction still gives N_min(k)=O_ε(k log^(1+ε)k) for every ε>0 when the *whole union* is required admissible, and therefore also under the weaker one-branch condition. The two conclusions coexist: the logarithmic exponent is one in the limit, but the leading k log k scale can never be attained by disjoint guarded one-point moves. Removing disjointness, sharing a longer guard, or making each bit move several points changes a hypothesis and is not ruled out by this argument.
