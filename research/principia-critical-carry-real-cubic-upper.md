# A matching cubic order in the real-tail relaxation

[Euler's weighted lower bound](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/research/principia-weighted-legendre-carry-cubic-constant.md) asks whether the cubic obstruction reflects the carry geometry or an integer-lattice obstruction. There is always a critical collision of length at most 1500 r³+25r+2 if the **tail carries may be real**. The starting carry and its full ramp to zero stay integral. Thus the integer-prefix/real-tail relaxation has order Θ(r³), while the all-order integer upper bound is still open.

## The required carry moments are an exterior signed measure

For r≥1 put b=17^r, D=17b+65, a=64/81 and λ=log(81/64). In reverse order e_j=81y_j−64y_(j+1) with y_0=b and y_L=0. The exact polynomial identity is zE(z)=(81z−64)Y(z)+64b. The condition that the first r Hasse marks of E at 1 vanish is equivalent, for every real polynomial p of degree <r, to
```text
sum_j y_j p(j) = −(64b/81) sum_(n≥1) a^(n−1) p(−n).
```
Indeed the exterior functional has generating function −(64b/81)/(z−a), analytic near 1 and with exactly the required Taylor coefficients there. Test on p(j)=binom(j,k), k=0,...,r−1.

Keep the greedy integer ramp y_(j+1)=max(0,ceil((81y_j−D)/64)) until the first zero y_s. For positive ramp entries the deficit d_j=b−y_j grows at least by d_(j+1)≥(81/64)d_j+1/64 unless we clamp to zero. Thus s≤ceil(log_(81/64)(17b+1))≤25r. The latter follows from (81/64)^25>290 and the ratio (17^(r+2)+1)/(17^(r+1)+1)<17. All ramp digits obey the two-sided cap, including the last edge to zero: where the unclamped next carry is nonpositive, the current nonnegative carry has 81y_j≤D. Put M=1500r³ and choose the remaining carries on the integer grid I={s+1,...,s+M+1}, then end at zero.

## The moment image contains the required target
Write S=max_[s+1,s+M+1] |p|. The [Legendre reproducing kernel](https://dlmf.nist.gov/18.2#v) of degree <r has absolute value at most r² on the unit interval, by |P_j|≤1 and Σ_(j<r)(2j+1)=r². Rescale it to this interval. The variation of |p| is at most 2rS by monotonicity between successive derivative zeros. The grid Riemann sum therefore gives
```text
S ≤ (r²/M)(sum_(j in I)|p(j)|+2r S)
  ≤ (2r²/M) sum_(j in I)|p(j)|, after absorption.
```
At distance u to the left of the interval, Chebyshev extrapolation gives |p|≤S exp(2r√(u/M)). For completeness, a polynomial bounded by one on [−1,1] cannot exceed |T_(r−1)| at an exterior point: otherwise subtract a suitable multiple of it from T_(r−1), obtaining alternating signs at the extrema and one more zero outside. Apply this after rescaling and use arcosh(1+2u/M)≤2√(u/M).

On the ramp this bound is ≤2S, as u≤26r. At −n it is ≤2S exp(λ n/2): split √(26r+n) by subadditivity, then use 2r√(n/M)≤λ n/2+2r²/(λ M). The subexponential factor is below two for all r≥1. Since Σ_(n≥1) a^(n−1)exp(λ n/2)=81/8, the required tail functional (exterior target minus the fixed ramp) is bounded by
```text
|F(p)| ≤ (50r+16)b S ≤ (132/1500)b sum_(j in I)|p(j)| < (b/10) sum_(j in I)|p(j)|.
```
The image of the real box |y_j|≤b/10 in the r-dimensional moment space is a compact centrally symmetric convex set. Its support in direction p is (b/10)Σ|p(j)|, so the support inequalities put the target inside the box image. This is ordinary finite-dimensional convex separation; it gives simultaneous moment matching, not just separate moment bounds.

The tail and the two zero-to-tail joins obey |81y_j−64y_(j+1)|≤145b/10<D. Telescoping gives weighted endpoint b, and the moments vanish as required. The length is s+M+2. Along with the cubic lower bound (whose positive-prefix mass argument only uses the cap and fixed b, not tail integrality), this gives Θ(r³) for the relaxed problem at the critical integral endpoint.

## What remains integer
The convex image argument leaves a constant fraction of the digit cap unused. It does not control the integer lattice of the moment map. The [explicit six-mark integer compiler](https://github.com/eliottcassidy2000/math/blob/f4781ccd70950608a66fccea5012bb6b1f9fa985/research/principia-six-hasse-marks-exact-length-1443.md) rounds and uses disjoint finite-difference packets, but no all-order bound here shows those packets fit in O(r³) sites. That is now a separate obstruction from real feasibility.
