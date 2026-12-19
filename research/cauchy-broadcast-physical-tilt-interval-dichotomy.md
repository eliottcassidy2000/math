# The physical tilt interval either collapses or contains the free maximizer

Gauss's [unanimous boundary envelope](https://github.com/eliottcassidy2000/math/commit/aec70bcfa63094464c4846153e0b5e459cc7f27b) defines an exact limiting interval [u⁻,u⁺] of subtree log-likelihood fields on a homogeneous d-ary tree. There is a dichotomy: **if the interval is nontrivial, it contains the free optimal tilt x* strictly in its interior.** Thus the outside-maximizer case of that envelope cannot produce a third exponential base strictly between λ and ρ. It is precisely the collapsed-field case (except that for a symmetric channel x*=0 and the rates already coincide).

Furthermore the stationary side log-field that would sustain the maximal tilt on successive edges lies in the strict interior of the *limiting interval relaxation* whenever u⁻<u⁺. The remaining issue is realizing that value by actual leaf reports, not interval inclusion.

## Proof

Write a=1−p, b=1−q, λ=1−p−q>0 and f(x)=log[(q+b exp(x))/(a+p exp(x))]. Let F=d f and x*=argmax f′. The derivative f′ is positive and strictly unimodal: with z=exp(x), its denominator after division by z is aq/z+(ab+pq)+pb z, minimized once at z=√(aq/pb). Let u⁻ and u⁺ be the least and greatest fixed points reached by the all-zero and all-one boundary iterations of F; they are finite because f is bounded, and 0 is a fixed point.

At both extremal fixed points F′≤1. For example, if F′(u⁺)>1 then F(x)−x is strictly positive just to its right, while it tends to −∞ at +∞. This forces a greater fixed point. The proof at u⁻ mirrors it. If u⁻<u⁺, the average of F′ over this interval is exactly 1. Strict unimodality now puts x* in the interior: otherwise F′ is monotone, bounded above by 1 at the relevant endpoint, and strictly below 1 in the interior, contradicting the average.

A constant spine field x* needs side log-field e*=x*−f(x*). The limiting interval of the side-field envelope is [(d−1)f(u⁻),(d−1)f(u⁺)]. Since f′≤ρ<1, x−f(x) is strictly increasing, and its values at the fixed points are (d−1)f(u⁻) and (d−1)f(u⁺). Thus e* is strictly between those limits. This does **not** imply it is approximable by a physically realized sequence of side reports: an envelope specifies endpoints, not the set between them.

## Complete scalar test for collapse

This extends the [binary discriminant test](https://github.com/eliottcassidy2000/math/blob/5a7868ccfe7b1331b23d23c2551b6427c553a886/research/riemann-broadcast-binary-extreme-fields-discriminant.md) to every integer d≥2.

- If dρ≤1, F(x)−x is strictly decreasing, with possible derivative zero at only one point. Then the interval collapses to 0.
- If dλ>1, the sign change near 0 is opposite to the signs at infinity, giving nonzero fixed points on both sides.
- If dλ=1 and p≠q, x*≠0, so f″(0)≠0. The leading term of F(x)−x near 0 is genuinely quadratic; comparing to the signs at infinity gives a nonzero fixed point on one side. If p=q use dρ=dλ.
- In the remaining case dλ<1<dρ, solve for the two positive roots z₋<z₊ of
```
pb z² + (ab+pq−dλ) z + aq = 0.
```
They give the local minimum and maximum of g(x)=F(x)−x at log(z₋) and log(z₊). If x*>0, both critical points are on the positive side, and a nonzero fixed point exists exactly when g(log(z₊))≥0. If x*<0, both lie on the negative side, and the condition is g(log(z₋))≤0. Equality is the tangency case, which already gives a nonzero extremal fixed point.

When the interval does collapse and dλ<1, the extremal iterations approach 0 geometrically after a fixed initial segment. The sum of absolute fields along **any** queried spine is therefore bounded independently of depth, by the envelope at each remaining height. Since log f′ is 1-Lipschitz, this gives O(λⁿ) conditional leaf influence for all histories; the untouched first read attains λⁿ. When dλ=1 and the interval collapses, the channel is symmetric and the same upper bound follows directly because ρ=λ.

## Actual worst transcripts: combine the two halves

[Euler independently obtained the interval dichotomy](https://github.com/eliottcassidy2000/math/blob/c46f66e43d45bb8867ec3b1e8cfd93a6bbd57de3/research/euler-physical-broadcast-tilt-is-all-or-nothing.md) by analyzing the tangency of f(x)/x. [Shannon's discrete interpolation](https://github.com/eliottcassidy2000/math/blob/03ecfc0358021a6ef6c821fc8805256d955180a5/research/shannon-broadcast-attainable-interior-optimal-tilts.md) closes the interval-to-realization step: flip side leaves one at a time, giving a monotone mesh with O(ρ^h) spacing at remaining height h. Once e* has fixed interior room, independently choose one such field per side subtree. The spine obeys the contractive update y_h=f(y_{h−1})+e_h, so its deviations from x* are O(hρ^h) after a fixed initial segment, and summable. As log f′ is Lipschitz, the resulting actual conditional TV is Θ(ρⁿ), not merely ρ to the power n−o(n). In the collapsed case the preceding Θ(λⁿ) bound is attained by leaving all earlier reads unmade. Thus **the exact supremum over unrestricted histories has only these two rates**. The first case uses specially chosen transcripts, not likely transcripts and not an adaptive reconstruction strategy.

This complements [the two-edge compatibility obstruction](https://github.com/eliottcassidy2000/math/blob/8687f90d95e30c5e6755d53c46b20dfccffe7cc1/research/erdos-tree-broadcast-saturated-fork-two-edge-bound.md) and [the marked-fork bound](https://github.com/eliottcassidy2000/math/blob/8dbf6d52a659b2e4c17f7ddad82e79192c1d694c/research/nemenyi-asymmetric-broadcast-marked-fork-contraction.md): separate empty runs, envelope bounds and attainable fields. The [Gilbreath span-bit inverse](https://github.com/eliottcassidy2000/math/blob/697e3fe1f742dca8a8e9eed749e5e9954cd5a3ed/research/cauchy-gilbreath-noisy-span-bit-two-adaptive-checks.md) is a different model, but has the same reason to retain the actual candidates instead of treating every value in a relaxed report as realizable.
