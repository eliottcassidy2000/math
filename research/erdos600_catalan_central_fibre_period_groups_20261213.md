# Catalan factors are the exact central fibre period group

Combine the [all-cap equality profiles](https://github.com/eliottcassidy2000/math/commit/12f5eabf5a59ff111c78f79d17d5e79169c74004) with the [two-width period-group argument](https://github.com/eliottcassidy2000/math/commit/34d46557093a21b367e6ea640459a78943332aa6) and [exact finite profiles](https://github.com/eliottcassidy2000/math/commit/70a82b13068978bd26541eea1c25023fb2e24ba6). Fix any page cap K≥2 and an even center count a=2k with k≥2.

Write C=binom(2k,k)/(k+1), the kth Catalan number. In the interior of the central chamber k/(k+1)<c/b<(k+1)/k, the exact eventual rounding loss has period lattice

    L = C·( Z(k+1,k) + Z(k,k+1) )

and period group

    Z²/L ≅ C_C × C_((2k+1)C).

In particular the index is (2k+1)C², independent of the page cap K. For k=2 this gives index 20. For k=3 it gives 175, with invariant factors 5 and 35.

**Derivation.** A tight chart's two orientation types have large-shore populations

    (U,V)=[binom(2k,k),binom(2k,k+1)]=C(k+1,k)

or their swap. The classified equality configurations are the independent sums of these two blocks with integer multiplicities t,t′, each either zero or at least K. In particular every lattice class other than zero has positive loss; every zero class sufficiently far from both chamber walls has zero loss. Tight widths of sizes K and K+1 in each orientation physically exist, so they generate the same L as the two primitive block dimensions. The chamber lattice argument then gives invariance under L deep in the chamber. A period not in L is impossible, since it would send a deep zero-loss width to a positive-loss width. The 2×2 integer basis matrix has determinant (2k+1)C² and entry gcd C, giving the two invariant factors by Smith form.

**Exact period on a ray.** For positive integer (u,v) strictly inside this chamber, the least eventual period along widths (b,c)=n(u,v) is

    (2k+1)C / gcd((2k+1)C, (k+1)u−kv, (k+1)v−ku).

It is the order of (u,v) modulo L, derived by the adjugate of the basis matrix. No smaller period can preserve the eventually tight rows, which occur exactly at multiples of that order. In particular the balanced period is (2k+1)C (10,35,126,... as k=2,3,4,...). The LP denominator alone can only see a divisor of 2k+1. The extra Catalan factor is the cost of using every actual center subset in an orientation, not a denominator of the real-valued optimum.

This is an exact local period at every even center width. It does not impose a compatible collection of fibre allocations on an arbitrary #600 host.
