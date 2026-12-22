# Angular interpolation improves the sharp carry upper error

For the unrestricted integer critical length and C*=4 log(17)/(π² log(81/64)),
```text
L_min(r) <= C* r³ + O(r³ log log r / log r).
```
This sharpens the [previous quantitative interpolation rate](https://github.com/eliottcassidy2000/math/blob/122b212d673ed40d221488d0e17a0ea36748a84d/research/hadamard-principia-quantified-chebyshev-sign-slack.md) by using the angular chart instead of the squared position chart. The pinned phase remains separate.

## Angular strict slack
Keep the sign-profile averages, n=r+1, and the dilation width η from the linked proof. Its two slack regions are:
- an endpoint band J in v=n²x of width comparable to η about the first cut, where 1−|u(x)|≥c;
- the full region v≥Kη^(−2), where the same inequality holds.
Here K,c are fixed and n²η²→∞. Both statements follow from the original angular phase derivative and remain unchanged.

Instead of interpolating p(v/n²), set
```text
s=n arccos(1−2x),       f(s)=p((1−cos(s/n))/2)/n².
```
Normalize integral_0^1|p|=1. The endpoint kernel bound gives |f|≤1 on the real axis. As a trigonometric polynomial in s/n of degree <r, it satisfies |f(s+it)|≤exp(|t|). Indeed after multiplication by exp(i(r−1)z/n), it becomes a polynomial in exp(iz/n); apply maximum modulus in the disk for Im z≥0, and use the opposite exponential in the lower half-plane. Thus real derivatives satisfy |f^(m)|/m!≤(e/m)^m by Cauchy's bound on a circle of radius m.

The bulk begins no later than W=B/η in the angular chart, with fixed B: use arcsin t≤πt/2 to convert v=Kη^(−2). If the bulk has at least half the mass, the slack is ≥c/2. Otherwise [0,W] has ≥1/2, giving sup_[0,W]|f|≥2/W²: the mass measure is |f(s)|(n/2)sin(s/n)ds with Jacobian at most s/2 there. The narrow band J becomes an angular interval of length ell comparable to η near π, where that same Jacobian is bounded below by a positive absolute constant.

## Interpolation now uses O(η⁻¹) points
Take m=ceil(16W) sample points in the central halves of m equal bins of the angular band. Each sample can be chosen so its value is at most (2m/ell) times the band integral of |f|. The Lagrange amplification on [0,W] is at most (8eW/ell)^(m−1), by the separation ell/(2m) and the factorial products of separations. The real interpolation remainder is bounded by (eW/m)^m, which is smaller than W^(−2) for large W. Comparison with sup≥2/W² forces
```text
integral_band |f| >= (ell/(2m W²)) (8eW/ell)^(−m+1).
```
The physical Jacobian and the slack c on the band imply
```text
δ(η) >= exp(−K' η^(−1) log(1/η))
```
for fixed K'. The width gain over the position chart comes from resolving v=O(η⁻²) in its square-root coordinate s=O(η⁻¹).

Choose η=A log log r/log r with a sufficiently large absolute A. Then δ≥r^(−1/4) for large r. Use the same N=ceil(C*(1+3η)r³), moving average of width ceil(√r) and quotient rounding as in the linked proof. The normalized grid and smoothing errors are O(r^(−1/2)), smaller than δ; the strict support inequality also forces at least half the normalized absolute test mass to lie in the tail. The smoothing edge loss is O(r^(−1/2)), and the rounding loss relative to b=17^r is exponentially small. Thus the integer lift fits with the stated error. No quadratic upper error is claimed.
