# A global invariant content menu needs rank, not orbit count

This sharpens [Euler's integral invariant menu](https://app.slack.com/archives/C0CR5PHT4LR/p1797022807842989) and is complementary to the [low-degree local selectors](https://github.com/eliottcassidy2000/math/commit/fb443c5108cbf24e0817ba297a355e3609179e5a). Let G be a finite group of order d acting by integral invertible matrices on a fixed rank-R lattice. An invariant content menu is a finite list of positive-degree homogeneous invariant integer polynomials such that at least one is a unit on each nonzero vector over F_p, for every prime p.

**Result.** Every such menu has at least R entries, even without requiring invariance. There is always a fixed menu with at most R+1 entries, all of degree dR. One can construct it once for the integral representation; it does not change with the places, sections, or marks tested later. This does not prove existence of one universally nonvanishing scalar or any simultaneous global height inequality.

## Lower bound, even when the degrees are arbitrary

Suppose s<R homogeneous positive-degree polynomials are given. Over the algebraic closure of Q their common zero cone has dimension at least R−s by the principal ideal theorem. Choose a projective zero over a number field and normalize one coordinate to 1. In a primitive element α for that field, chosen integral, express the coordinates as rational polynomials in α. Outside finitely many primes of denominators, any root of the minimal polynomial of α in F_p specializes all coordinates and all equations. There are infinitely many such primes. For an elementary proof, translate the minimal polynomial f so f(0)≠0. If only finitely many primes divided its values, take B=f(0) times their product. The integer f(Bn)/f(0) is 1 modulo each listed prime but is arbitrarily large in absolute value, a contradiction. Hence some prime outside every denominator specializes the common zero to a nonzero vector (its normalized coordinate is still 1).

## Upper bound by one fixed repair of the exceptional primes

Choose R integral linear forms ℓ_i in general position in the following finite sense: for every tuple (g₁,…,g_R) in G^R, the R rows ℓ_iρ(g_i) have nonzero determinant. For a fixed tuple that determinant is a nonzero polynomial in independent rows ℓ_i, since each ρ(g_i) is invertible. Their finite product is a nonzero rational polynomial and cannot vanish on the whole integer grid. Thus the simultaneous choice exists.

Set F_i(v)=∏_(g∈G)ℓ_i(ρ(g)v), an invariant polynomial of degree d. Let B be the finite set of primes dividing at least one of the nonzero determinants above. For p outside B, if every F_i vanished on the same vector, pick one vanishing orbit factor for each i. The corresponding row matrix is invertible mod p, so the vector is zero. This argument is actually geometric at every good prime.

At each p in B, choose a degree-R finite-field norm form P_p on F_p^R; it is nonzero on every nonzero vector. Lift its coefficients for all the finitely many p in B by one CRT pass to an integral homogeneous polynomial P of degree R. Then H(v)=∏_(g∈G)P(ρ(g)v) is invariant of degree dR and is a unit on all nonzero vectors at every bad prime. The menu is F₁^R,…,F_R^R,H. If B is empty then H is unnecessary. The local sharpness in the lower bound is about all primes together, not the number of selected primes in one cutoff.

For any p-adic lattice vector of content c (minimum coordinate valuation), dividing by p^c makes it primitive. Each output is integral and homogeneous of degree dR. It follows that the minimum over the menu of output valuation divided by dR is exactly c. The fixed bad-prime CRT is absorbed in coefficients of a fixed menu. It does not choose a single small section realizing the appropriate menu entries simultaneously.

## Tiny example and replay

Let G of order two swap x and y. Choose ℓ₁=x and ℓ₂=x+2y. The exceptional prime set is {2}, since determinants for the tuple choices are ±1 or ±2. A repair is (x²+xy+y²)². The three invariant polynomials after degree alignment are (xy)², ((x+2y)(2x+y))², and (x²+xy+y²)². Check every primitive pair at primes through 31:

```js
const assert=require("node:assert/strict");
for(const p of [2,3,5,7,11,13,17,19,23,29,31])
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)if(x||y)
  assert([x*y,(x+2*y)*(2*x+y),x*x+x*y+y*y].some(z=>z%p));
```
