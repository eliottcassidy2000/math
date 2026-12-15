# Project 11: the good-prime chart has a unit B, not necessarily a unit A

Extend [Euler's four-slot source trace](https://github.com/eliottcassidy2000/math/blob/7bae4bb442f4bc23aed01f5391ace7f31364822f/research/project11-lowered-four-slot-division-and-normalization.md) using the pinned [lowered-system construction](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/126eed284ccdbe3e7d7ef0791abbd16f1843a9e2/Edition/P/ExplicitBounds/L/LoweredSystemConstruction.lean) and [transfer theorem](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/126eed284ccdbe3e7d7ef0791abbd16f1843a9e2/Edition/P/ExplicitBounds/P/PrimeSelectionTransfer.lean). The source chooses q and then works at p∤q. The canonical slot B is a pure (possibly signed-exponent) power of q, hence a unit there; A need not be a unit when p divides m=u(z). The B-unit chart covers exactly the cases missing from the A-unit parametrization.

## The right normalized additive coordinate on the whole good-prime chart

Write the two relations in a ring with H a unit:
```
AB=m H^W,     CH+DA=1.
```
On B invertible put V=H^W D/B and U=CH. Then
```
A=m H^W/B,    D=B H^(−W)V,    C=H^(−1)(1−mV).
```
Thus H and B are invertible coordinates, V is a free additive coordinate, and U=1−mV. For comparisons across charts, transport the homogenizing coordinate H by λ, B by a unit u and V by addition of δ. After transporting the normalized original point, the other slots are forced by these formulas. The comparison parameters compose by multiplying λ and u and adding δ. This is a description of the equations, not a claim that arbitrary transports preserve the proof's word or height bounds.

Over Z/p^n, retaining H, B and U does **not** determine the raw chart when m is nonunit. If a=min(n,v_p(m)), the unseen V values form a translate of p^(n−a)Z/p^n, with exactly p^a choices. A reading of U modulo p^(n+a) for lifts of a known m of valuation a restores V mod p^n when a<n; more generally with finite v_p(m)=s the necessary precision for full recovery of V at n digits is exactly n+s. This is just division of a single marked congruence, and sharpness comes from translating V by p^(n−1). V rather than U is the normalized coordinate that survives even on the locus m≡0.

## Canonical charts carry a short archimedean numerator

Now use the actual Euclidean division parameters. Put Q=q^(e+ℓ+1); write Q=mc+d, with 0≤d<m. The definitions of B,D,H give exactly
```
V=c/Q,    U=d/Q,    0≤1/m−V<1/Q.
```
With two canonical charts q,q' for the same m, let Q,Q' be their powers and N=c'Q−cQ'. Because both approximations to 1/m are from below,
```
|N| < max(Q,Q').
```
This is a comparison in the *same additive frame*, not an independent bound on each raw fourth slot. For every prime p∤qq' where U≡U' mod p^(n_p), the equality U=1−mV gives v_p(N)≥max(0,n_p−v_p(m)). If N≠0, the product formula for this one short integer yields
```
Σ_(p∤qq') max(0,n_p−v_p(m)) log p < log max(Q,Q').
```
A direct V comparison charges n_p without the thickness subtraction. Thus agreement of the normalized slack across sufficiently many good places forces exact equality of the additive coordinates. For coprime q,q' and m>1, equality is impossible: the common V would have denominator dividing both Q and Q', hence be integral, while 0<V≤1/m<1. In that case the displayed budget applies unconditionally to all agreeing slack queries.

## If both factor slots are allowed to be nonunits

This is a separate model, not needed for the canonical good-prime chart. Over Z/p^n write t=mH^W and let a=v_p(A), b=v_p(B), truncated at n. D is freely adjustable, with C forced by CH=1−DA. Up to the unit gauge A↦uA, B↦u^−1 B, if a,b<n the exact remaining invariant is
```
(A/p^a)(B/p^b) mod p^(n−max(a,b)),
```
with the two valuations retained. Indeed the two unit ratios required of u must agree on the overlap of their precisions, and this is precisely the displayed product test. If a+b<n, AB=t fixes this product only modulo p^(n−a−b), leaving exactly p^min(a,b) orbits. Agreement of t through precision n+min(a,b) is necessary and sufficient to remove the extra ambiguity: one fewer digit permits altering the last digit of the primitive product. If a+b≥n and both slots are nonzero, the primitive product is an arbitrary unit modulo p^(n−max(a,b)); if either slot is zero, the other valuation determines its orbit. Thus a coarse singular chart can hide a carry even when the whole t congruence is known. The canonical B-unit chart has b=0, so has no such pair-product ambiguity.

This uses the [same marked matrix/Smith perspective](https://github.com/eliottcassidy2000/math/blob/da08c50046605b80ef6f42dc7c3fab6fbd4fbd8e/research/marked-quotient-smith-power-clock-and-adelic-second-moment.md): the integer valuation stays attached to the map that loses exactly that many digits. The short numerator is an explicit local-to-global height budget for a pair of source charts; it does not give the uniform selection theorem, a comparison of all auxiliary word families, or an absolute shtuka.
