# Sharp signed A5 weights once the principal RH is supplied

[Euler's separated-principal test](https://github.com/eliottcassidy2000/translations/commit/4ef2340d908668d731868168805b3692b8309410) clears the [order-five blind face](a5_order_five_only_principal_free_hecke_obstruction.md) by adding a separate ζ bound. This allows a much smaller coefficient than 24 if one keeps the explicit linear main term. The sign of that main term determines **which** prime knots to sample.

Let L/Q have group A5. For good primes let θ_j be the log-weighted prime sum for Frobenius of order j, j=1,2,3,5, with j=1 the split primes. Assume RH for ζ_Q. Take rational A>0 and B,C,D≥0, and put

    S(x)= Aθ₁(x) − Bθ₂(x) − Cθ₃(x) − Dθ₅(x),
    h=(A−15B−20C−24D)/60.

Then for

    A > max( 4D−5B, 5C−6D, 3B−4C ),

RH for ζ_L is equivalent to the eventual lower bound S(x)≥h x−K√x log²(2x). If h<0 it suffices to check negative-jump prime knots, i.e. the primes in the included order classes among 2,3,5. If h≥0 it suffices to check split-prime knots.

In particular **given principal RH**, the order-five-only companion test can use split weight 5, instead of 24, and order-five weight −1. Check it at order-five primes P:

    5θ₁(P) − θ₅(P) ≥ −(19/60)P − K√P log²(2P).

The strict threshold in this formal order model is A>4 for D=1,B=C=0. Likewise the single-class thresholds are A>3 for order two and A>5 for order three. No prime inequality is proved by these reductions.

## Exact order cone with the principal removed

Write U for the sum of the two degree-three characters, V for degree four, and W for degree five. At a point to the right of the critical line write u,v,w for the local orders of their L-functions (u is the sum for the degree-three pair). The principal order is zero by hypothesis. The Hecke inductions for U and W show u,w≥0, and the degree-five field has zeta ζ_Q L(V), so v≥0 too. Conversely every triple in this nonnegative cone is allowed by the formal positivity restrictions: actual irreducible character directions already provide its extreme rays. This is not an assertion that Artin L-functions realize those local orders at actual points.

With the induced cyclic augmentation packets in the [blind-face analysis](a5_order_five_only_principal_free_hecke_obstruction.md), the weight row is h Reg+(B I₂+C I₃+D I₅)/2. Their nonprincipal decomposition rows in (U,V,W) are respectively (3,4,5), (1,1,1), (1,1,2), and (1,2,2). Thus its off-line order at the point is

    (3h+B+C+D)u + (4h+B+C+2D)v + (5h+B+2C+2D)w.

Every coefficient is strictly positive precisely at the stated threshold. Consequently the weighted logarithmic derivative has nonnegative off-line zero orders and detects any zero of ζ_L there. A coefficient zero misses its formal extreme ray; a negative one violates nonnegative order on that ray. This gives sharpness **for this positivity argument**, not logical failure of all possible analytic criteria on the boundary. Since the coefficients are rational, one can multiply them by an integer before using a logarithmic derivative to avoid any branch ambiguity.

## Why the knot orientation reverses

The main term h x removes the pole at one in the weighted Mellin transform. Then the common one-sided Landau argument applies as in [Shannon's Frobenius criterion](https://github.com/eliottcassidy2000/math/blob/1c5986de470592950b8f70a978c6b52fd6e3d167/research/dedekind_rh_one_sided_frobenius_coloring_knots.md), since higher Euler powers are holomorphic in Re(s)>1/2 and detected zeros have negative log-derivative residues. Conversely under RH for L, the weighted bound follows from the explicit formula for the relevant fixed Dedekind fields: the I_d rows are Reg−X_(C_d).

If h<0, the centered score S(x)−h x **increases** between negative-jump primes, since the deterministic drift and split jumps are nonnegative. Evaluate it just after the previous negative knot; the monotone error majorant then propagates its lower bound. This requires no prime-gap estimate. If h>0, use the next split knot instead: between positive jumps the raw score cannot increase, and the next-knot expression hP−K√P log²(2P)−A log P eventually increases with P. If h=0, use the same next split knot and the eventual comparison P≤2x from qualitative Chebotarev. In particular one should not transplant a future positive-knot propagation to the negative-main-term test without additional control.

## Exact coefficient check

```js
let trials=0;
for(let A=1;A<=80;A++)for(let B=0;B<=5;B++)for(let C=0;C<=5;C++)for(let D=0;D<=5;D++){
 const h=A-15*B-20*C-24*D;
 const signs=[3*h+60*(B+C+D),4*h+60*(B+C+2*D),5*h+60*(B+2*C+2*D)];
 const safe=A>Math.max(4*D-5*B,5*C-6*D,3*B-4*C);
 if(safe!==signs.every(s=>s>0))throw Error("sign chamber");trials++;
}
console.log(trials);
```
