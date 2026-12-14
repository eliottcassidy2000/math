# Thickening the 17-clock distinguishes the choice of seam mark

For the [strong-tournament path parity trade](https://github.com/eliottcassidy2000/math/blob/fbdc82fb6d2e6e8f1d9cae055e3dc1607d4216fa/research/ramanujan_chan_pak_strong_tournament_path_parity_trade.md), charge the intrinsic return arc weight w≥1. All other rises still cost one. At depth d≥1 the signed count polynomial is
```
D=(1-X)^d B,    B=(4X)^d+X^w(6(2+3X))^d.
```
Let p be odd and p∤w. Fold exponents cyclically at N=p^e m with e≥1 and p∤m. These claims concern the common divisibility of the *signed multiplicities*, not the residues taken by individual paths.

1. **Pure clock:** put q=p^e, b=q/p, φ=q−b, k=max(0,floor((d−b)/φ)). The exact common p-content exponent is k, except that one more is gained when
```
p=17;   d≥q−2;   d≡q−2 mod φ;   2d≡5w mod 17.
```
2. At e≥2 the same conditions read w≡6 mod 17, d=q−2+kφ. Thus unweighted w=1 has the exceptional digit at size 17 but **never** at higher 17-powers. The intrinsic six-weight seam, by contrast, has its first extra digit at depth 287 on the 289-clock. After normalizing by the common content, its leading order is 17.
3. **Mixed clock:** if m>1, the common p-content exponent is always zero. A nontrivial prime-to-p phase detects a difference in the first digit, even when the corresponding pure clock hides digits.

## Proof on a pure clock

Write Y=1−X and r=d−kφ. The [weighted pure-clock reduction for unit steps](https://github.com/eliottcassidy2000/math/blob/873663a9e990e2786a8f242c447d224f25cedd0d/research/gilbreath_cyclic_apex_trade_all_prime_power_digits_and_support_20261214.md) says that Y^d has exact content k and reduces after division to an element of exact Y-order r. If k>0 then b≤r<q, and for k=0 we have r=d<q.

At X=1 the order s of B mod p is at most 2. It is zero unless (4/30)^d=−1 mod p; for p=3,5 the constant is a unit directly. In the cancellation case the logarithmic derivative of the summand ratio has numerator 2(d−w)−3wX and denominator X(2+3X). Since p∤w, the root is simple unless 2d=5w mod p, when it is exactly double. For r+s<q the first normalized digit survives unchanged in order r+s. If r=q−1 then d≡0 mod (p−1) and B(1)≡2, so that position cannot gain a digit. The only possible gain is r=q−2 and s=2. Now d≡−1 mod (p−1) and the ratio condition forces 4=−30, hence p=17.

To check the gain is exactly one, expand B=b_0+b_1Y+Y²V with b_0,b_1 divisible by p and V a unit modulo Y and p. Y^(d+2) has exact content k+1 and, after division, leading order b. The first two terms, after the same division, have orders at least q−2 and q−1 and cannot cancel it, since q−2>b at p=17. At e≥2 the residue of d is −2 mod 17 because φ is divisible by 17. This gives w=6 mod 17, as claimed.

## Proof on a mixed clock

Over the algebraic closure of F_p, pick a nontrivial m-th root ζ. The factor (1−X)^d is a unit at ζ. For p=3 the return summand vanishes mod p and the first summand is a unit there. Otherwise, if 2+3ζ=0, the first summand still survives. In every other case both summands are units at ζ. Their ratio has the same logarithmic derivative as above. Its numerator has degree one with nonzero linear coefficient, so B cannot vanish to order 3 or more at ζ. Since X^N−1 has order q≥3 at ζ, D is nonzero on that component modulo p. Therefore the integer residue counts cannot all be divisible by p. This differs from the [ordinary-count thirteen-clock example](https://github.com/eliottcassidy2000/abstract-structures/blob/91671f7ac0c897669ab66af77e239bd0646b9a65/cards/marked-ray-escape/chanpak-physical-cube-thirteen-clock.md), where a physical factor becomes zero on a clock.

Exact circular convolution checked 24,320 cases across ten pure or mixed clocks, four seam weights, and d≤640, skipping weights divisible by p. At size 289 and weight six the verified first two exceptional depths are 287 and 559. This is an example of marked local gluing; the claims neither determine ordinary Chan–Pak counts nor supply global descent or a Gilbreath wall estimate.
