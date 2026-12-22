# Keeping the signs inside the Chebyshev kernel gives cubic constant 9

Building on [Shannon's second-kind Chebyshev bound 9.47291](https://github.com/eliottcassidy2000/math/blob/28cd3b9fce5c6fffbae1fcffd9ad95639ee6bfea/research/shannon-principia-critical-carry-chebyshev-u-cubic-upper.md), keep the signs of the interior Chebyshev factors until after summing the whole ramp. In the unrestricted signed integer carry model,
```
limsup L_min(r)/r^3 <= 9.
```
This says nothing about the pinned phase or convergence of Collatz.

## The integrated signed kernel

Use the [same ramp and smoothed integer lift](https://github.com/eliottcassidy2000/math/blob/46462baa4cd74784ffe8a1b951e352fb733421b0/research/littlewood-principia-critical-carry-smoothed-tail-cubic-upper-21.md), with M=floor(C r^3). Set b=17^r, λ=ln(81/64), τ=ln(17)/λ, and A=τ/C. For ramp entry y_j let d_j be its distance to the left of the tail interval. Define W_k=Σ_j (y_j/b) U_k(1+2d_j/M), summing over the nonzero ramp sites, and U_k the Chebyshev polynomials of the second kind. They are positive and increasing in k at every exterior argument. The dual norm of the ramp functional, divided by b, is bounded above by
```
sup_(0<=θ<=π) | (4/(π M)) Σ_(0<=k<r) W_k sin((k+1)θ) |.
```
This is the weighted reproducing formula combined **before** taking absolute values: set x=cos θ on the interior, where sqrt(1−x²) U_k(x)=sin((k+1)θ). There is no assumption on signs of the unknown test polynomial.

For the greedy ramp, b−y_j is O((81/64)^j) before the zero clamp: its recurrence is bounded above by (81/64)(b−y_j)+65/64. At the clamp the prior deficit is already a fixed positive fraction of b for large r. The earlier upper bound s/r<=τ+o(1) thus has a matching lower bound; y_j/b tends to 1 uniformly for j/r<=τ−δ at every fixed δ>0. Since contributions of an O(δr) strip are O(δ) after normalization, a uniform exterior Riemann sum gives
```
r^(-2) W_k = (C/2) f_A((k+1)/r)+o(1),
f_A(x) = (cosh(2x sqrt(A))−1)/x,  f_A(0)=0.
```
Indeed at d_j≈rt and k+1≈rx, U_k/r tends to sinh(2x sqrt(t/C))/(2sqrt(t/C)), and integration in t gives the formula. Uniform convergence follows from the hyperbolic-sine formula, extending continuously at t=0. Consequently for θ=z/r with 0<=z<=12 the kernel converges uniformly to
```
(2/π) ∫_0^1 f_A(x) sin(z x) dx.
```
For θ>=12/r, the monotone coefficients give by Abel summation |Σ W_k exp(i(k+1)θ)|<=W_(r−1)/sin(θ/2). Since sin(θ/2)>=θ/π on [0,π], the limiting sup there is at most 2 f_A(1)/12.

## A rational bound for C=9

The inequality 12.024<τ<12.033 is verified by comparing 81^12024 and 81^12033 to their corresponding powers of 64 times 17^1000. So |A−1.337|<0.001. On this short range f_A(1)<4.2 and max |∂f_A/∂A|<6 (for instance expand the positive hyperbolic series at A=1.337 and bound its tail geometrically). Thus the large-θ bound is below 0.7. For small θ, use a mesh 1/100 in z and check the series for the integral at A_0=1.337. Before the factor 2/π it is
```
Σ_(k>=1,l>=0) (4A_0)^k (-1)^l z^(2l+1) / ((2k)! (2l+1)! (2k+2l+1)).
```
Terms k>12 and the uniform Taylor sine remainder after degree 65 together are <10^(-12) on this mesh, by the geometric ratio for the cosh terms and 12^67/67! for the Taylor remainder. The following check bounds every grid integral by 1.484 (the largest rounded absolute value is at z=2.03). Fixed-point rounding loses <396·10^(-18).
```js
const S=10n**18n, F=[1n];
for(let j=1;j<=68;j++)F[j]=F[j-1]*BigInt(j);
let max=0n;
for(let i=0n;i<=1200n;i++){
 let y=0n;
 for(let k=1;k<=12;k++)for(let l=0;l<=32;l++){
  let e=2*l+1;
  let n=S*5348n**BigInt(k)*i**BigInt(e);
  let d=1000n**BigInt(k)*100n**BigInt(e)*F[2*k]*F[e]*BigInt(2*k+e);
  y+=(l&1?-1n:1n)*(n/d);
 }
 if(y<0n)y=-y;
 if(y>max)max=y;
}
if(max!==1483457705287613509n)throw Error(max.toString());
```
Between grid points the integral changes by at most 4.2/200, since |sin(zx)−sin(z'x)|<=|z−z'|x. Replacing A_0 by A costs at most 0.006 before normalization. Together with π>3.14 this gives a limiting kernel norm below 0.97. The external geometric target and the small p-to-q discrepancy are lower order, and derivative-variation trapezoid control transfers the L1 norm to the grid sum, as in the prior corrected proof. Choose the moving-average box amplitude 0.98b and a fixed width sufficiently large to have 0.98(17+128/W)<17. Its support covers the marked target; exact quotient rounding costs o(b) per edge. This proves the claimed 9.

## Archive lenses

- [Gate-to-gate signed Brownian Bessel spectrum](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/kaczynski_brownian_gate_overlap_bessel_spectrum_20261212.md): signed overlap has spectral cancellations that its absolute envelope does not see. Here this is implemented literally by retaining the interior factors as a signed sine transform.
- [Carousel twin-transfer dominant fold](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/ramanujan_carousel_twin_transfer_dominant_fold_and_bessel_crossover_20261212.md): the endpoint scaling and the fixed-parameter asymptotic differ; use angular scaling near the endpoint and a separate Abel estimate away from it.
- [October typed-analogy audit](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/07-reflections/typed-analogies-legendre-tournament-and-problem-classification-klein-20261025.md): separate identifying an observed limit from proving it is the only outcome. The signed kernel yields a sufficient bound on one admissible model, not identification of the actual optimal carry or the pinned phase.
