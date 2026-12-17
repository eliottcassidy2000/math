# Sharp finite precision for the four-site 3-adic obstruction

This sharpens [Euler's exact local exclusion](https://github.com/eliottcassidy2000/math/blob/91682964be95ea025f1faee5eaca96b83be9eb9a/research/gilbreath-four-site-quartic-rational-injective-3-adic.md). Its all-height rational reconstruction theorem is unchanged. The new question is how many digits certify the obstruction for the opposite alternating stencils.

Use primitive integral data (at least one site is a 3-adic unit), terminal valuation k=min(v₃(c),v₃(w))≥1 finite, and residuals F_j=3Δ_j+c^j+w^j for Δ_j=a^j+u^j−b^j−v^j. The exact least uniform precision **n such that F_1,…,F_4 cannot all vanish modulo 3^n** is
```
n=3         when k=1,
n=3k+1      when k≥2.
```
The lower examples can be lifted to positive strict four-site chambers of opposite signs, so the threshold is not an artefact of a coincident labelled site in the residue model.

## Unit-square shortcut at k=1

If all F_j vanish modulo 27, then Δ₂ has valuation 1 and Δ₄ vanishes mod 9. As Δ₃≡Δ₁ mod 3, the cubic and quadratic residuals show that the two pairs of sites have equal first two moments mod 3; hence the same unordered residues and the same number of units. For a 3-adic unit x, (x²−1)²≡0 mod 9, so x⁴≡2x²−1 mod 9. For a nonunit both powers are zero mod 9. The equal unit counts therefore give Δ₄≡2Δ₂ mod 9, contradiction. This bypasses the extra digit loss in the exact-proof quotient.

## Stronger general finite bound

Suppose k≥2 and all residuals vanish mod 3^(3k+1). Then v₃(Δ₂)=2k−1, Δ₄≡0 mod 3^(3k), and Δ₃≡CΔ₁ mod 3^(3k) with C=c²−cw+w² and v₃(C)≥2k. The unordered pairs agree mod 3 as in the preceding paragraph, and at least one unit occurs in each.

If both entries on each side are units, use Euler’s variables t,d,z,h,B,K. The cubic relation gives dK≡−3th mod 3^(3k), with K/3 a unit. Since v₃(h)=2k−1, d/h is integral and division by 3h leaves k digits, more than enough to reduce mod 3. The quartic identity then gives Δ₄/(2h)≡B≠0 mod 3. This contradicts the assumed quartic precision.

If one entry per pair is a unit, align a,b as the units (with a≡b mod 3), and u,v as the nonunits. Put r=min(v₃(u),v₃(v)) and L=v₃(u²−v²). The high quartic congruence gives
```
v₃(a−b) ≥ min(3k,L+2r).
```
If both nonunits vanish or u²=v², use the lower bound 3k alone and contradict Δ₂ immediately. Otherwise comparing valuations in Δ₂ shows L=2k−1: if L is smaller, the nonunit term is uniquely of lowest valuation, and if L is larger both terms are too divisible. Thus r≤k−1, the two nonunits have the same valuation r, and J=v₃(u−v) is either r or 2k−1−r. The displayed bound is greater than J, hence v₃(Δ₁)=J. The cubic contribution of the nonunit pair has valuation 3r when J=r with opposing unit signs, otherwise it has valuation J+2r+1=2k+r, by writing u²+uv+v²=(u−v)²+3uv. Both values are below 3k and below 2k+J. Meanwhile the unit cubic has valuation at least min(3k+1,2k+2r), strictly greater than the relevant nonunit value. Therefore Δ₃ cannot agree with CΔ₁ modulo 3^(3k). This proves the upper threshold.

## Sharp witnesses and strict chamber representatives

Put h=3^(k−1) and initially use (a,b,c)=(1,1,3h), (u,v,w)=(h,4h,6h). The first two F_j vanish exactly, F₃=54h³ and F₄=612h⁴. Their respective valuations are 3k and 4k−2. Thus they vanish simultaneously through precision n−1, with n as stated. Put M=3^(n−1), and take the strict integer representatives
```
(0,1,1+M,2M+3h),     (0,2M+h,3M+4h,4M+6h).
```
They preserve every residue, including terminal valuation k. The gaps of the first are strictly increasing and its raw linear moment is 3h−M<0; those of the second are strictly decreasing and its raw linear moment is M−3h>0. Thus the sign-normalized quartic jets agree modulo M in the actual strict alternating chambers. No exact Q collision or prime realization is claimed.

Archive transfers: [the marked integral comparison](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) charges the actual lost digits after division; the [two lattice reductions miss a mixed direction](https://github.com/eliottcassidy2000/math/commit/5c5dd57ee0ed3839c9c83787d6f70175eb86c21a) motivates holding both moments rather than separate feasibility flags; [strict chamber anchors and rational height](https://github.com/eliottcassidy2000/math/blob/c7d0437c031ebcfb588a9402c32e64ff6a6797e3/research/gilbreath-four-site-quartic-real-collision-cross-stencil-exclusion.md) separate a modular witness from either exact real or rational realization.
