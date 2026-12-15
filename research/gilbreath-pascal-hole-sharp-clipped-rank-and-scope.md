# Exact maximum holes on a clipped physical interval

For the [Pascal hole independence test](https://github.com/eliottcassidy2000/math/blob/2ff2e0c78e91a06309b7de5be811e97ea46714db/research/gilbreath-pascal-holes-exact-clipped-generating-polynomial.md), let L=n₀+1 and W=P−e be the clipped width. Actual possible high-hole slots are precisely the consecutive interval [L,W). The exact maximum number of holes allowed by the column-direction test is
```
h_max = min(L, max(W−L,0)).
```
This is not an estimate of how many occur in an actual prime collar.

The upper bound is dimension L and the number of eligible physical columns. For the lower bound, **every** L consecutive integer arguments give an invertible L×L Pascal evaluation matrix for the functions binom(u,j), 0≤j<L, over F₂. At starting index zero this is lower triangular with diagonal one. Translating the start by a uses Vandermonde's binomial identity, which replaces the columns by an upper triangular change of basis with diagonal one, so leaves invertibility unchanged. If there are at least L eligible slots, take the first L of them. If there are fewer, extend them to a run of L consecutive arguments, which proves those eligible rows are already independent. This argument does not need to count dyadic wraps, and works in every characteristic by the same integral unitriangular translation.

Thus the refined distinct-odd-residue lower bound max(L,W−L) in the genuine high-range case is exactly sharp *as a dimension-and-direction statement*, separately at every P,e,s. The special forbidden shapes still matter when asking which proposed residues can be missing or how many maximum sets exist; they cannot force a larger per-row mandatory odd count on the basis of clipped Pascal directions alone. In particular improving the aggregate P²/3 lower bound needs a coupling of row shapes or additional integer constraints, not merely improving the single-row rank algorithm.
