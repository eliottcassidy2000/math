# Dyadic phase twists produce exponentially many sparse Gilbreath cycles

[Euclid's time dilation](euclid-gilbreath-dyadic-time-dilation-transients-and-even-cycles.md) repeats each raw bit a=2^k times and lifts one width-H period-P cycle to width aH and period aP. There is an additional family of masks: XOR one arbitrary a-periodic phase word onto the repeated raw tape. At most a−1 low derivative orders change. The high derivative orders still recover the old state, so the masks make genuinely distinct cycles, not just different descriptions.

Let the old states v(t)=(∇c_t,…,∇^H c_t) have weight ≤s with H>2s and least period P>1. Here ∇=1+backshift over F₂. For any a=2^k≥2, there are **at least 2^(a−2) distinct cycles of least period aP** associated to this old cycle at width aH and cap as+a/2−1. This new cap is still strictly below half the width. Different base cycles at the same H remain distinct.

## Exact weight law

For a periodic mask b_h set c'_(at+h)=c_t+b_h and write B_r(h)=∇^r b_h on phase indices mod a. Since ∇^a=1+backshift^a, B_r vanishes identically for r≥a. Let S_h be the set of orders 1≤r<a with binom(r−1,h) odd, and M_h=2^(k−popcount(h)). Only the low orders 1,…,a−1 change relative to Euclid's repeated tape. On them the unmasked driver equals v_0(t)·1[r∈S_h], where v_0 is the old first derivative. Consequently the exact new weight is
```
M_h wt(v(t)) + number of nonzero B_r(h), 1≤r<a
   − 2 v_0(t) · number of such nonzero B_r(h) with r∈S_h.
```
For h≠0 we have M_h≤a/2, so the weight is at most (a/2)s+(a−1)≤as+a/2−1 (a nonconstant orbit has s≥1). At h=0, require at most a/2−1 nonzero B_r(0). The map b↦(B_1(0),…,B_(a−1)(0)) is a bijection modulo constant masks: the full map including b_0 is unit triangular in the cyclic input order b_0,b_(−1),…,b_(−a+1). Exactly half of the a−1-bit vectors satisfy the requirement, giving 2^(a−2) masks. When an old state achieves weight s with first derivative zero, this requirement is also necessary within the phase-mask family.

## Period and distinctness

Derivatives numbered a,2a,…,aH project the lift at each h to exactly v(t). Since this projected nonconstant word changes only at phase zero, any shift preserving it has to be a multiple of a. Its quotient shift has to be a multiple of the old least period, so no smaller period or phase identification is possible. Period aP holds by the explicit derivative and mask formulas, even if the original raw c itself was not P-periodic. Two masks producing the same lifted orbit would likewise have to agree after a shift divisible by aP. At phase zero their low derivatives then agree, so they differ only by a constant mask. This proves the distinctness count.

Applying this to [Shannon's two period-21 cycles](shannon-gilbreath-sparse-overlap-uniform-width-and-two-21-cycles.md), both of weight ten throughout with a zero first derivative at some phase, gives exactly 2^(a−1) cycles *within these two lifted families* at width 21a and cap 21a/2−1. In particular there are at least **8 period-84 cycles at width 84, cap 41**, and **128 period-168 cycles at width 168, cap 83**. Direct replay of raw bits, both seeds and every phase mask modulo constants for a=2,4,8 gave respectively 2,8,128 pairwise disjoint periods and maximum weights 20,41,83. The replay reconstructs the initial raw word from the two named width-21 seed states by triangular inversion, advances each old state by its unique sparse successor, and checks every enlarged absolute Pascal address by binary differences. The count is not a classification of all cycles at those widths and says nothing about prime realization.

The modular analogy with the [odd-dilation digit compiler](erdos-gilbreath-odd-dilation-driver-digit-phase-compiler.md) is exact in one useful sense: a scale change leaves a recoverable projection of the original data, while phase information becomes an independent register. Here the mask exists only in the low derivative slots; it cannot change the projected old cycle.
