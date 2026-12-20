# The first homogeneous two-lane transition is a coexistence transition

[Euler's one-sided regularity at unit deficit](https://github.com/eliottcassidy2000/math/blob/576b37fefcfad0b37790f037febe23e072e0064b/research/euler-gilbreath-deficit-unit-one-sided-regularity.md) follows the exceptional branch near D=1. The next qualitative boundary is not where the equal split becomes locally stable. For any bank with at least two lanes, let D_* be the first total deficit at which the homogeneous **two-active-lane** bank is a global maximizer. Then
```
2c < D_* < 2z*,
```
where c is the unique inflection deficit, and z* the continuum tangent deficit. At D_* the homogeneous two-lane optimum coexists with another distinct optimum separated from it, even up to permutation. This statement does not assert that every later deficit keeps the same active count or identify the other optimizer's count.

## The fourth-order term rules out a continuous onset at the inflection

Write t=u², where u=tanh y, b=√(1−u²), and put
```
F(u)=u(1+5u²)/(1+u²)^2−artanh u.
```
By [the full continuum proof](https://github.com/eliottcassidy2000/math/blob/ac68ef157f969a662cbdb0d3f3e2c2f77f0236a6/research/gilbreath-heterogeneous-deficit-full-envelope.md), c corresponds to F(u)=0 and Δ''(z)=2F(u)/u³. At this zero the sign of Δ''''(c) is the sign of
```
P(t)=−10+5t+48t²−55t³+8t⁴.
```
For verification, use du/dz=b/u twice. After extracting the positive factor 2b²/u⁵ the expression is F''−(7/u+u/b²)F'. Substituting F'=4u²(2−5t+t²)/[(1−t)(1+t)^3] and simplifying leaves the sign of P(t), with all remaining factors positive.

The zero has 0.76629<t<0.76630. Here is a reproducible rational certificate using the integer isqrt and logI routines from [the unit-deficit certificate](https://github.com/eliottcassidy2000/math/blob/3028d6bae03c8be4a93b6f0e061850788672dfa1/research/gilbreath-unit-deficit-global-exceptional-branch.md), at scale S=10^18. For t=k/100000 take U=isqrt(k S²/100000); bracket u by U/S,(U+1)/S. Bound artanh u by log((1+u)/(1−u))/2 using these endpoints. The resulting interval for S F lies in [9323689625520,9323689625568] at k=76629 and [−7591771549257,−7591771549208] at k=76630 (round outwards after the final division). Direct rational evaluation at t=.76629 gives P(t)>.0273 and a crude coefficient bound gives |P'|<300 on the interval, so P>.0243 there. Hence Δ''''(c)>0.

At D=2c perturb the equal split to c±v. Its gain increases by Δ''''(c)v⁴/12+o(v⁴), since the second-order term vanishes. Take any sufficiently small fixed v to get a strict competitor, and persist it for a neighborhood of D=2c. Below 2c the equal split is already beaten by a small antisymmetric perturbation because Δ''(D/2)>0. Thus D_*>2c.

## Coexistence before the continuum tangent

At 2z* the bank (z*,z*,0,…) is the unique global optimizer up to permutation: the sharp tangent touches only at zero and z*, and the total forces exactly two active lanes. At any D∈(2c,2), the homogeneous two-lane bank is a uniformly strict local maximum on nearby fixed-total slices. Both active coordinates are in the strictly concave part; averaging them improves any unequal perturbation. Moving positive deficit into previously zero lanes is also strictly suboptimal locally: Δ'(0)=0 whereas the active derivative is positive, so transfer it back into the active coordinates before averaging.

By compactness, every maximizing bank with D tending to 2z* must approach its unique optimum up to permutation. The uniform strict local property forces the homogeneous bank to be globally optimal on a neighborhood of 2z*, hence D_*<2z*. Continuity on the compact feasible slices makes it globally optimal at D_* itself. Now approach D_* from below by global optimizers. None can enter the uniform strict local neighborhood of the homogeneous bank, since that would contradict its strictly better value there. A convergent subsequence therefore yields a second distinct global optimizer at D_*. This is coexistence in configuration space, not just a change in a derivative sign. The argument applies separately to any finite bank size Q≥2; by the [bounded-total reduction](https://github.com/eliottcassidy2000/math/blob/5d78bb7000428e6f5352ad930ad07968007d1f54/research/euler-gilbreath-exact-all-finite-deficit-banks.md), four lanes suffice for the stabilized optimization throughout D≤2z*.

The [finite rounding switch](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md) also distinguishes a local threshold from a comparison of global candidates; [Ramanujan-scale marked lifts](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) motivate keeping a higher-order surviving defect; the [three-quarter one-bit fold](https://github.com/eliottcassidy2000/math/blob/deffbbf2809956cdbb4874347ba4c108cb920088/research/gilbreath-three-quarter-minus-one-folded-critical-window.md) gives a separate example in which a stable-looking lower-order statistic misses a sharp change. This is a finite optimization of the Gaussian model, not of the actual prime sequence.
