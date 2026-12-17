# Universal dyadic dilation for strict increasing apex stencils

This extends the [three-site tent construction](https://github.com/eliottcassidy2000/math/blob/150177f3062f611fe4c5b4a8a36cb534b2e67355/research/gilbreath-dyadic-plus-one-apex-sharp-three-site-support.md) and [single-site erasure criterion](https://github.com/eliottcassidy2000/math/blob/703600d7df9742788cee0718217b4888cace800d/research/littlewood-gilbreath-polynomial-apex-exact-erasable-sites.md).

**Theorem.** Let w be any strict increasing-tape stencil for the iterated absolute-difference apex at depth d≥2. Inserting one zero between each pair of its entries gives another strict increasing-tape stencil, now at depth 2d. The universally valid positive integer dilation factors are exactly powers of two. At depth d=2^k≥4, if the midpoint coefficient is required to vanish, the minimum support is exactly four, not three. These are integer-tape chamber results, not results about consecutive-prime realization.

## Why monotone dilation works

Write P(w) for the list of proper prefix sums. In an inverse coefficient chain w→a→v→... the necessary and sufficient link condition is sum w=0 and |a|=|P(w)|, and analogously at every link. At the initial input fold specifically, increasing input requires a=−P(w). Every compatible chain ending at apex coefficient +1 gives a strict increasing integer witness by backward integration of positive row values.

Let I insert zeros between entries, R repeat each entry twice, and B replace each entry x by (|x|,−|x|). Unrestricted dilation of a reachable v follows by replacing each successive link v→u by I(v)→B(u)→I(u). However, its first link need not preserve increasing input.

To repair the first link, start the new chain I(w)→R(a); this has exactly the forced negative prefix sums. Put Q_j=a_1+...+a_j, Q_0=Q_m=0. After R(a) choose the vector M with successive pairs (Q_(j−1)+Q_j, −2Q_j), omitting the last zero. These are the alternating signs of the proper prefix sums of R(a). The proper prefix sums of M are (Q_1,−Q_1,Q_2,−Q_2,...,Q_(m−1),−Q_(m−1)), so the next vector can be B(v). Then take I(v) and the unrestricted stretched tail. This proves a full realization without changing the initial signs. Iteration gives all powers of two. For necessity, take the depth-2 stencil (1,−2,1): at depth 2h, every odd Pascal site must survive, so a three-site stencil would require 2^popcount(2h)≤3. Thus h is a power of two.

## The four-site midpoint-erasing optimum

All stencils at depth ≥2 kill constant and linear inputs in the site index: after the first (positive) difference the linear input is constant, and the second fold annihilates it no matter the programmed signs. At depth d=2^k the endpoints have weights of magnitude one, and all interior weights are even. If only one interior weight survives, it cannot be zero; zero sum forces equal endpoint signs and interior weight of magnitude two. The first moment then forces the surviving interior index to be d/2. Hence erasing the midpoint requires at least four sites.

A depth-four strict chain is
```
(1,−2,0,2,−1) → (−1,1,1,−1) → (1,0,−1) → (1,−1) → (1).
```
One increasing integer witness is (0,1,5,14,20), with positive apex 1. Dyadic dilation gives precisely weights (1,−2,2,−1) at indices (0,d/4,3d/4,d) for every d=2^k≥4. Both endpoint signs and the erasure are exact, not just modulo two. Every erased site can vary locally on the resulting strict chamber, including the midpoint. The lift was replayed through depth 512 by checking every adjacent coefficient-chain link and the initial negative-prefix condition.

Archive comparisons: the [cyclic-bank census](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/gilbreath-cyclic-lucas-exact-bank-census-and-resolution.md) uses dyadic refinement to propagate entire objects; the [two-digit carry seam](https://github.com/eliottcassidy2000/math/blob/d0542a7ccaa121f934787ca99c62fac4869810dd/research/gilbreath-two-deficient-lucas-digits-carry-and-rigid-omissions.md) is another instance where preserving a boundary constraint requires more than repeating the bulk; [marked reads and common witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) motivates comparing individual invisibility with invisibility under a support budget.
