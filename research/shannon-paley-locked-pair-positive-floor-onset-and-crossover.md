# Positive Paley radius floor: exact onset law and angle crossover

Extend [Euler's locked-pair floor](https://github.com/eliottcassidy2000/math/blob/0e9bf6032e3d0b8ec2ce6fb97eaabcf11ad506fb/research/euler-paley-locked-pair-with-sign-anchor-radius-floor.md). Take k≥1 independent sign-paired fields, one separate locked field with cos(V−a), cos(V+a), and l independent singleton fields. All independent angles are uniform; fix 0<a<π/2. Write C=min(cos a,sin 2a), r0=C/2, s=sin a, b=cos 2a, and h=arcsin(C)/π. The half-range R has floor r0. Its exact onset is

```
Pr(R≤r0+ε) ~ h^l · 2^(2k+2)/(π^(k+1)(k+1)) · ε^(k+1)
  × { 1/[b(1−b)^(k+1)]    if a<π/6,
      1/s + 1/[b(1−b)^(k+1)] if a=π/6,
      1/s                   if a>π/6. }
```

Thus the small-radius exponent is replaced by an onset exponent k+1, independent of l. At the 60-degree **separation**, two disjoint geometric mechanisms turn on simultaneously. With one anchor pair and no singletons, the two one-sided coefficients at a=π/6 are 64/π² and 16/π², and exactly at the transition their sum is 80/π². This is a local phase-model result, not a claim that a Paley face-alias with nonopposite locked signs exists (indeed [full rational two-torsion restricts ordinary split Paley blocks to ±](https://github.com/eliottcassidy2000/abstract-structures/blob/7c81b4ad7a5b0cb7cc4843238caa3971a57884c0/abstract-concepts/paley-full-two-torsion-one-harmonic-frobenius-decoder.md)).

## Exact integral and local geometry

Let P=max |cos U_i|, with CDF G(t)^k where G(t)=2 arcsin(t)/π on [0,1]. By symmetry take V uniform in [0,π/2]. Set x=cos(V−a), y=cos(V+a), so x≥y. Without singleton fields the exact CDF at radius r is

```
(2/π) ∫_0^(π/2) 1[x−y≤2r] G(max(0,min(r,2r−x,2r+y)))^k dV.
```
The interval must contain ±P and both locked endpoints, so its width ≤2r is equivalent to the four displayed bounds. For r near r0, the integral localizes at the minimizing phases from Euler's elementary floor calculation. The same localization works with singleton fields since including them only increases the range.

### Coalescence region

At V=0 the locked points coincide at cos a. For a>π/6 this is the unique minimum on [0,π/2]. At a=π/6 it remains one of the two minima. Expand x=cos a+sV+O(V²), y=cos a−sV+O(V²). The upper limit for P is 2ε−sV+O(V²), and 0≤V≤(2/s)ε+O(ε²). Since G(P)~2P/π, integration gives
```
(2/π)(2/π)^k (2ε)^(k+1)/(s(k+1)).
```

### Zero-crossing region

The competing phase is V0=π/2−a where x=sin2a and y=0. Write V=V0+t. Then x=sin2a−bt+O(t²), y=−t+O(t²). Here b>0 since this phase is a minimum only for a≤π/6. The locked spread bound gives t≤2ε/(1−b)+O(ε²), and the upper limit on P is 2ε+bt+O(t²), requiring t≥−2ε/b+O(ε²). In this shrinking interval the other upper limits are inactive. Integration gives
```
(2/π)(2/π)^k (2ε/(1−b))^(k+1)/(b(k+1)).
```
The minima are separated by a positive angle so their leading masses add at equality.

All these integrals are justified by rescaling V or t by ε and dominated convergence on bounded intervals; outside the indicated neighborhoods the width exceeds C by a fixed positive margin.

### Independent singletons

At either minimum, after the sign anchor collapses the limiting interval is [0,C] or its reflected copy. All independent singleton values strictly inside have no effect on the event at small ε; any value outside by a fixed margin prevents it. Their density has no atoms at interval boundaries. Dominated convergence multiplies the leading mass by [F(C)−F(0)]^l=h^l, as claimed.

## Critical moving-angle layer

The abrupt change is resolved by letting a=π/6+κ ε with fixed κ and measuring radius relative to the *moving* floor. The difference between cos a and sin2a has derivative −3/2 at π/6, so their half-widths differ by (3/4)|κ|ε+O(ε²). Let A_c,A_z be the coalescence and zero-crossing coefficients at a=π/6 including h^l. Then
```
lim ε^(-(k+1)) Pr(R≤r0(a)+ε)
 = A_c + A_z (1−3κ/4)_+^(k+1) if κ≥0,
   A_z + A_c (1+3κ/4)_+^(k+1) if κ≤0.
```
Simply replace ε in the nonwinning phase's local integral by its remaining radius budget above that phase's own minimum. The same bounded rescaling argument applies, with a zero leading mass if the remaining budget vanishes. Thus the local read budget changes linearly in angle and its probability cost polynomially in the surviving phase-space dimension.

This separates a floor, its rare-event exponent, and the crossover coefficient. The two distinct geometric minimizers are reminiscent of [Bott smoothing cuts](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md), [two regular 24-site actions with different carriers](https://github.com/eliottcassidy2000/math/blob/ac7581aa2e02219d8c75495fb3e3f6f91f8c0551/research/twenty-four-cell-no-regular-s4-action-hurwitz-comparison.md), and [square vs hexagon coupled digit minimization](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md). These are inspirations, not additional hypotheses.
