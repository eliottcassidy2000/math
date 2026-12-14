# The real norm of a common rational Frobenius clock reads Kakeya holes

**Proved for the elementary abelian clock G=(C_p)^d.** For a common rational Frobenius operator with augmentation one, write ||U||_1 for the sum of the real absolute values of its coefficients in the natural shift basis. A shift has norm 1. Every nonshift has norm at least **3−2/p**, and this is attained for every d≥2. In the binary case, any nonshift has real row-sum norm at least 2 and total negative coefficient mass at least 1/2. The result is about normalizing a common rational operator, not about height under arbitrary basis changes.

This builds on the [phase-forest classification](https://github.com/eliottcassidy2000/math/blob/9620011f09cc2597912709d09fa9ab8b4c086c8a/research/rule90_common_rational_abelian_frobenius_phase_forest_denominators_20261214.md). The phase of the Fourier value at a character χ is f(χ)/p, where f is a homogeneous function from the dual vector space to F_p (f(kχ)=k f(χ)). Shifts are exactly the linear phase functions.

## Plane dictionary

In dimension two each one-dimensional dual subspace specifies one affine line L in the physical plane: the positions g where χ(g)=f(χ) for a chosen nonzero representative χ. The resulting p+1 lines cover one of every direction. Conversely, one line per direction specifies exactly one homogeneous phase. If A_g counts how many lines meet g, Fourier inversion gives
```
U_g=(A_g−1)/p,
negative mass = uncovered_points/p,
||U||_1 = 1 + 2·uncovered_points/p.
```
Indeed a dual line contributes p−1 if its mark agrees and −1 otherwise, and the trivial character contributes 1. Thus uncovered sites, and only those sites, have negative weight. A pencil through one point gives a shift. This is the same finite-plane carrier as [Faber's Kakeya incidence problem](https://doi.org/10.1016/j.jnt.2006.09.009), but to prove the norm *gap* we want the largest union short of full coverage, not the smallest union.

Let r be the largest concurrence if the lines are not a pencil. It satisfies 2≤r≤p. The r lines through a most-concurrent point leave (p+1−r)(p−1) holes. Every other selected line meets the r lines at r distinct points and adds at most p−r new sites. With s=p+1−r, at least s(p−s)≥p−1 holes remain. A pencil of p lines and one parallel translate of its missing direction has exactly p−1 holes, proving the minimum and the gap. For p>2 equality forces r=p: the other endpoint r=2 has binom(p+1,2) pair intersections and no triples, leaving p(p−1)/2>p−1 holes. Thus for odd p there are exactly p²(p+1)(p−1) planar equality phases, by choosing the unique center, moved direction, and nonzero shift. For p=2 the four nonshift phases are all equality cases.

The plane formula also translates [Blokhuis–Mazzocca's exact minimum planar Kakeya size](https://arxiv.org/abs/0911.4370) into **maximum** real norm p−1+1/p for odd p. At p=2 the maximum is 2 by the elementary pencil calculation. The odd-prime maximum here uses that cited theorem; the norm gap does not.

## Higher elementary clocks and integer/positive scope

Any nonadditive homogeneous phase fails additivity on some independent pair of dual vectors. Restrict to their two-plane. In the physical group this is quotient pushforward to a two-dimensional quotient, which cannot increase coefficient ℓ1 norm by the triangle inequality. The phase is still nonadditive there, so the plane gap applies in every dimension. Conversely embed a planar extremizer through any two-dimensional subgroup, preserving its coefficients and norm. For the associated rational convolution, the marked real ℓ∞→ℓ∞ matrix norm is exactly this same absolute row sum. A normalized nonnegative common rational operator therefore has to be a literal shift; in particular ordinary unweighted positive combinations of clock shifts do not realize a nonshift after normalizing total mass. This is not an obstruction for arbitrary positive tournament constructions with a different carrier, and not a global shtuka theorem.

The archive's [finite torus Kakeya carrier](https://github.com/eliottcassidy2000/math/blob/98cd373e82ea4772d623b3fb30352012e4adfd44/01-canon/theorems/THM-4235-finite-four-dimensional-torus-kakeya-quadratic-carrier.md) keeps the represented direction rather than replacing a geometric line by a count. Here that same kind of mark is needed in each Fourier sector; quotient preserves it on the retained two-plane but may cancel coefficient mass in discarded directions.

## Exact small-plane checks

Use the p lines x+j y=d_j (0≤j<p) and the line y=d_p. Enumerate each intercept tuple in F_p^(p+1), and count uncovered sites by direct substitution. For p=2 the hole counts {0,1} have multiplicities {4,4}; p=3 gives {0,2} with {9,72}; p=5 gives {0,4,6,7,8} with {25,600,8000,4000,3000}. These are geometric replays, not assumptions in the proof.
