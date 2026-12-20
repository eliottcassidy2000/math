# Every dyadic seam in the four-label carry has two universal zoom profiles

[Euler's exact zoom at 1](https://github.com/eliottcassidy2000/math/blob/577920b0e1fb02c46fbd60e8cfbd3bd4e39e88c0/research/euler-omission-four-label-exact-seam-zoom.md) gives a fair side and one invariant distance law. This is one case of an exact response formula at **every dyadic seam**, after retaining the integer part. At 1/2 the two sides share the same singular leading law, and their entire signed imbalance is a rescaled copy of the law at 0.

## A two-row identity

Use the [marked carry matrices](https://github.com/eliottcassidy2000/math/blob/3940cbcd6e90b31c8f4b84aa1caeb7b468cfef19/research/erdos-omission-four-label-binary-carry-gluing.md), with states numbered 0,…,5. Let w=(3,1,2,2,1,3)^T and r=(0,0,0,6,1,0). For a nonnegative row x, define
```
a(x)=4x_0+x_2,     b(x)=4x_1+6x_3+4x_5.
```
Multiplication by M_0 sends x to (a(x),0,0,b(x),x_3+4x_5,0). Therefore for k≥2,
```
x M_0^k = 4^(k−1) a(x) e_0^T + 6^(k−2) b(x) r.
```
The two rows on the right are eigenrows, at weights 4 and 6. They define probability laws G and F on fractional suffixes by rows e_0^T and r with terminal normalizations 3 and 13, respectively. Thus G(t/2)=G(t)/2 and F(t/2)=3F(t)/4 for their distribution functions. The actual origin law conditioned in any dyadic interval [0,2^(−h)) is G after scaling; the seam at 1 gives F on either side. The profiles are distinct by their half-cell masses.

## All seams, including exact side imbalance

Let z be a dyadic grid point of depth m in [0,2]. On each adjacent length-2^(−m) cell form its row x from the named initial integer part and the m fractional bits; replace x by xJ on the **left**, so both sides read increasing distance from z. A missing side has zero row. For either side, at scale 2^(−m−k), k≥2, its pushforward by distance divided by the scale is the following finite measure on [0,1]:
```
[3·4^(k−1) a(x) G + 13·6^(k−2) b(x) F] / [4·8^(m+k)].
```
This follows directly from the two-row identity and applies to all Borel subsets, as it first holds on every suffix cylinder. In particular surviving sides have local exponent log₂(4/3) when b(x)>0 and exponent 1 otherwise; when both coefficients vanish the side is empty at sufficiently small scales. The two *unnormalized* reflected laws agree exactly at every sufficiently fine scale iff their ordered coefficient pairs agree; conditional distance laws agree iff their nonzero pairs are proportional. These conclusions have no finite-word or independent-noise approximation.

At z=1/2 the oriented rows at depth one are x_left=4e_5^T and x_right=4(e_1+e_2)^T. Both have b=16. Their a-coefficients are 0 and 4. Thus the reflected right profile is the left profile plus a positive multiple of G. At total depth h=m+k≥3 the excess mass is exactly (3/16)·2^(−h), matching the [ranking of the next two cells](https://github.com/eliottcassidy2000/math/blob/3f40efec25810175eb0483943b117da84cfed6c5/research/erdos-omission-four-label-marked-seam-four-largest-cells.md). More strongly every measurable distance test has excess (3/16)·2^(−h) times its G-probability. The right side's conditional profile converges to F with a correction of order (2/3)^h in total variation, and the exact correction is a positive mixture of G and F, not an asymmetric perturbation of the exponent.

The atlas's [across-fold seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) suggests orienting both readouts before comparison. The [marked Toda seam](https://github.com/eliottcassidy2000/math/blob/fcfb3abe6798d75e061c01ddf9f88e1b94e99555/research/qft-toda-star-marked-integral-and-coxeter-seams.md) keeps the common frame while separating layers; here the distinct contraction factors 1/2 and 3/4 supply the layers directly. Euler's [finite-entropy comparison](https://github.com/eliottcassidy2000/math/blob/505a78a7b7685e4270cb2c01266eeec67f00b6f6/research/euler-omission-four-label-strict-entropy-dimension.md) concerns typical information; neither local profile exponent is that typical dimension.

Scope: the omission-host reference digit law, not the unrestricted Erdős problems.
