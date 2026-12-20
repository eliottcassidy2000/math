# An endpoint weight that isolates the Ferrers wrap correction

[Euler](https://github.com/eliottcassidy2000/math/blob/3fe3525cfa7b377a67e633103be3e1ed82ea0be0/research/euler-ferrers-quantile-next-order-jump-layer.md) derived the individual clipped layer. [Kaczynski](https://github.com/eliottcassidy2000/math/blob/e55f012fdc63f6c18284d3152941b165e17d1d48/research/gilbreath-ferrers-quantile-jump-layer-averaged-measure.md) and [Littlewood](https://github.com/eliottcassidy2000/math/blob/4bf928cd861845676c806e4c4b8822b83d660248/research/littlewood-ferrers-jump-layer-weak-cubic-measure.md) get the averaged cubic measure; [Weil](https://github.com/eliottcassidy2000/math/blob/3dcb2bb9e2b7596e03dda0b53fd458e733cbd4f7/research/weil-ferrers-quantile-phase-averaged-jump-measures.md) gets the quartic distribution. [Hadamard](https://github.com/eliottcassidy2000/math/blob/93843f63141466bc970e3956dca78cd3618b70a6/research/hadamard-ferrers-weak-all-order-jump-law.md) independently gives the all-order interior expansion including the mixed-scale measure below. The logarithmic form gives a separate result: an exact endpoint formula and a sharp positive error for a slope-weighted full phase average that includes the wrap.

Let eta=3^(-n), delta=(3/8)^n, s=eta*v, a(v)=1/[2(1+2 eta*v)], q=Q/8. For a test phi compactly supported in (1/3,1), set
```
I = int phi(v) [8^(2n) R(eta*v) - 2 q(v)^2/a(v)] dv.
```
Derivatives below act in phase and the integrals are against Stieltjes measures. For twice continuously differentiable phi,
```
I = delta/64       int phi d(Q^3)
  - 3 delta^2/1024 int phi' d(Q^4)
  + eta delta/16   int v phi d(Q^3)
  + O_phi(delta^3).
```
Since delta^2 >> eta*delta >> delta^3, the third displayed term is a genuinely separate asymptotic scale. It is strictly positive for nonnegative phi that sees any interior jump.

## Exact identity and all orders

Euler's confined integral gives the shifted-minus-unshifted positive parts with height q and slope a. Substitute u=a(v)w in the integral over w, and then set
```
z(v) = log(1+2 eta*v)/(2 eta).
```
At fixed u the shifted input is v+3 delta u/a(v). Thus 1+2 eta*v is multiplied by 1+12 eta delta u, and z is translated by
```
L(u) = log(1+12 eta delta u)/(2 eta).
```
This is exactly the conjugacy from affine dilation to translation: it keeps the moving seam rather than freezing its slope. Put B(z(v))=(1+2 eta*v)^2 phi(v); the square includes the Jacobian as well as 1/a. Let x(t) be the threshold for the monotone q to reach height t. Endpoint conventions at t or v are immaterial. Layer cake now gives
```
I = 8 int dt int_0^t du int_[z(x(t))-L(u)]^[z(x(t))] B(y) dy .
```
In this formula one may extend q monotonically by constants outside a compact interval surrounding the support; for large n this changes no positively weighted strip. Only heights in the range of the extended q are integrated. Every jump uses the entire interval of heights between its one-sided values. Overlapping phase strips cause no double counting problem because t is still retained. This is an instance of the atlas distinction between a marked seam and its collapsed read.

For any M>=1 and phi in C^M, this exact formula gives terms through order delta^M, with O_phi(delta^(M+1)), by replacing the innermost integral with
```
sum_(j=0)^(M-1) (-1)^j B^(j)(z(x(t))) L(u)^(j+1)/(j+1)! .
```
Both L and all indicated derivatives are uniformly controlled on the compact support as n grows. In particular L(u)=6 delta*u+O(eta delta^2) uniformly. The first term then equals (delta/64) int (1+2 eta*v)^2 phi(v) d(Q^3), up to O(eta delta^2). The second equals (-3 delta^2/1024) int phi' d(Q^4), up to O(eta delta^2). The other errors, including eta^2 delta, fit O(delta^3) because eta<delta. These formulas use the pushforward of t^j dt under x(t), equal to d(q^(j+1))/(j+1); they require no separation or differentiability of the dense jump set.

## Full phase: an exact weighted endpoint formula and sharp error

Use the discontinuous test phi(v)=(1+2 eta*v)^(-2) on [A,B]=[1/3,1], zero elsewhere. Then B(z) in the preceding section is just an interval indicator (rename it to avoid confusion with the endpoint). Continue Q immediately above 1 by Q_ext(v)=8Q(v/3), as in Kaczynski's wrap calculation. Write q_X=q(X+) for X=A,B, using that continuation, and set
```
h_X(y) = (1+2 eta*X) (exp(2 eta*y)-1)/(2 eta)
K(b) = int_0^b (b-u) L(u) du .
```
Translation of the interval integral at fixed u gives the exact formula
```
I = 8 int_(u>=0) du int_0^L(u)
      { [q(B+h_B(y))-u]_+ - [q(A+h_A(y))-u]_+ } dy .
```
As above, the u integral is truncated at any sufficiently large fixed common confinement bound; this device also keeps the continuation local. This telescopes the dense interior jumps to the two strips *beyond* the endpoints.

In fact
```
I = 8[K(q_B)-K(q_A)] + Theta(delta^(1+log_3(8))),
```
where the error is positive and bounded above and below by fixed positive multiples of that scale. The two tails are exactly the same function of ordinary phase displacement: for all sufficiently small h>0,
```
q(A+h)-q_A = q(B+h)-q_B = Q(h)/8 .
```
Indeed Q(A+h)-Q(A+)=Q(3h)/8 and Q(3h)=8Q(h) on the first digit cell; above B the scale wrap gives Q_ext(B+h)-Q_ext(B+)=Q(h). Also h_B(y)>=h_A(y) and q_B>q_A. The function [b+e-u]_+-[b-u]_+ is nondecreasing in both b and nonnegative e, so the strip-tail difference is pointwise nonnegative. Each tail is O(y^beta), beta=log_3(8), and the integration strip has length O(delta), proving the upper error bound. For a fixed nonempty closed u interval strictly between q_A and q_B, the lower-end bracket has no tail increment at all for large n, whereas the upper-end increment is Q(h_B(y))/8. The digit scaling gives Q(h) bounded below by a positive multiple of h^beta, and L(u) is comparable to delta on that interval. Integration gives the sharp lower bound. Here q_A=7/576, q_B=7/72. The slope weight and the known wrap are both essential to this argument; no statement about actual consecutive primes follows.
