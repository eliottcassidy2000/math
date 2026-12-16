# Signed quartics sharpen the four-hole octic width fence

Hadamard's [positive box projection](https://github.com/eliottcassidy2000/math/blob/c34cfb8ef92a9d060856381df8da5824faaf2b07/research/gilbreath-octic-positive-box-geometry.md) improves the first-moment width constant from 8 to 72/5 using a nonnegative quartic. Both orientations of a physical slot, taken together, give a stronger inequality: a signed quartic on the box is bounded by its *absolute value* on the full bank. A fixed three-polynomial bank raises the leading constant to **84/5** when both gaps diverge sublinearly. In particular, it excludes gap pair (64,128) at width 1,048,576, including all placements and lone signs.

## Three rational tests

Normalize the full pair line to [−16,16], equally spaced including endpoints. For center c≥0 use a monic quartic with the indicated four roots, and choose its sign so its value at c is positive. At negative centers reflect the input.

| Center range | Roots | Uniform mean A of the absolute quartic |
|---|---|---:|
| [0,17/4] | −14,−8,13,16 | 10909.728125 |
| [17/4,87/8] | −15,−12,−6,14 | 14805.334375 |
| [87/8,16] | −16,−14,−8,1 | 48703.984375 |

The decimals are exact: integrate the polynomial separately between its four listed roots and the interval ends, taking absolute areas and dividing by 32. On each center range, log of the absolute polynomial is concave, being the sum of four logarithms of positive affine distances. Hence its minimum is at an endpoint. Direct endpoint substitution gives |q(c)|≥(21/10)A in every range. Normalize Q=q/q(c), so Q(c)=1. From the product rule, on the entire full interval, |Q′|≤4·32³/((21/10)A)<6 and |Q″|≤12·32²/((21/10)A)<1. A Riemann sum for |Q| on the equally spaced full bank of b slots is at most (10/21)b+289: on each left-endpoint interval use Lipschitz constant 6, totaling at most 16·6 in the unweighted sum; the remaining right endpoint is bounded by 1+32·6.

## Apply both signs, not positivity of one orientation

The box identity on degree≤4 tests is
```
box − lone = full − 2 flips.
```
Each available full-pair slot has weight +1 or −1 on the right, so box(Q)≤sum over all b slots |Q|+|lone(Q)|. Hole gaps x,z give box mass 8xz, exact weighted center c, and both box and lone supports in distance δ=8(x+z+3)/(b−1) of c on the normalized line. The geometric sums in the lone correction have total variation at most 2(x+z+1). The box is centered, so the linear Taylor term vanishes and Q″ bounds its quadratic remainder. In full,
```
8xz (1−δ²/2) ≤ (10/21)b+289 + 2(x+z+1)(1+6δ).
```
This gives b≥(84/5−o(1))xz when min(x,z)→∞ and x+z=o(b). In a fixed-short-gap family the explicit lone term stays in the inequality; it is not automatically lower order.

At b=131072 with x=64,z=128, δ=1560/131071<0.012. The left side exceeds 65,531 while the right is below 63,120. This cuts a branch that passes the two-measure Gram test at that width, without checking any individual placement. The other branches still need either tighter signed witnesses or genuine distinct-flip sets. This is a frozen-probe result only; no prime-gap realization is implied.
