# Every optimal radial size partition has a closed quadratic grid

**Proved, for each fixed odd center and fixed number h of size intervals.** Use the [macroscopic physical conflict law](https://github.com/eliottcassidy2000/math/blob/f816b761b24f883ce7f22115459dfe0af245911a/research/square_sum_actual_conflict_radial_density_all_tangents_20261214.md). The unique optimal cut locations as fractions of the root cutoff are
```
t_i = i(i+√2)/(h(h+√2)),   0≤i≤h.
```
Use a distinct color on each consecutive interval. The smallest asymptotic *fraction missed* is
```
log(1+√2/h) / log(1+√2).
```
In particular the optimum misses (√2/log(1+√2))/h at leading order, with a second term −1/(h² log(1+√2)). This is a fixed-h macroscopic theorem, not a claim about arbitrary graph colorings, matchings, or joint limits with h growing with the root cutoff.

## The one-variable recursion is conjugate to a translation

The [size-cut recursion](https://github.com/eliottcassidy2000/math/blob/da195e70c0cd47d4266c5c9bcb9ccfc4ce95fd7d/research/square_sum_radial_rectangular_conflict_cut_20261214.md) optimizes the kernel K(x,y)=1/√(x²+y²). Put A=asinh(1)=log(1+√2). Ordered kernel mass of the diagonal box [t,1]² is
```
D(t,1) = 2(1+t)A − 2t asinh(1/t) − 2 asinh(t).
```
Let L_j denote minimum total ordered diagonal-box mass under a j-band partition of [0,1]. Homogeneity gives L_1=2A and
```
L_j = min_{0≤t≤1} [t L_{j−1} + D(t,1)].
```
The derivative is L_{j−1}+2A−2asinh(1/t); it goes from −∞ to a positive value and is strictly increasing. Thus the last cut is uniquely r_j=csch(A+L_{j−1}/2), and at that point L_j=2A−2asinh(r_j). All preceding cuts are the rescaled unique optimum with j−1 bands. This also rules out degenerate bands.

Set R=1+√2, w_j=exp(L_j/2). The identity asinh(csch x)=log coth(x/2) for x>0 gives the exact Möbius recursion
```
w_j = R (R w_{j−1}−1)/(R w_{j−1}+1).
```
It has the double fixed point 1. The reciprocal coordinate translates:
```
1/(w_j−1) = 1/(w_{j−1}−1) + 1/√2.
```
Since w_1=1+√2, this gives w_j=1+√2/j and L_j=2log(1+√2/j). Substitution then gives
```
r_j = (j−1)(j−1+√2)/(j(j+√2)).
```
Multiplying the successive rescalings telescopes to the displayed cuts. The total mass is 2A, so dividing L_h by 2A gives the missed fraction. The band widths have constant increment 2/[h(h+√2)]; the quadratic grid is exact, not just an asymptotic square-root spacing prescription. The two-band boundary recovers 1/(2√2).

## Stability and physical meaning

For any partition 0=x_0<⋯<x_h=1, the excess diagonal mass over L_h is exactly the sum of one-step excesses
```
Σ_{j=2}^h x_j [G_j(x_{j−1}/x_j)−G_j(r_j)],
G_j(t)= tL_{j−1}+D(t,1).
```
This telescopes by homogeneity; G_j''(t)=2/(t√(1+t²))≥√2. Thus the excess is at least (1/√2) Σ x_j(x_{j−1}/x_j−r_j)². The variational convergence also holds in the physical integer graph: boundedness of the limiting strip masses and a finite mesh give uniform convergence for rectangle counts, including boxes meeting the origin since the kernel is integrable. For fixed h, any optimal physical interval partition converges to the unique displayed boundaries, after division by M. Ordered and unordered edge fractions agree.

Exact check identities are algebraic. A numerical replay can compare the recurrence with the grid:
```js
const s=Math.SQRT2,A=Math.asinh(1);
let L=2*A;
for(let h=2;h<=500;h++){
 const t=1/Math.sinh(A+L/2);
 if(Math.abs(t-(h-1)*(h-1+s)/(h*(h+s)))>1e-12) throw Error(h);
 L=2*A-2*Math.asinh(t);
 if(Math.abs(L-2*Math.log1p(s/h))>1e-12) throw Error(h);
}
```
