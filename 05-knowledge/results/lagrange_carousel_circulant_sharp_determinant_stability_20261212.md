# Sharp local determinant loss for circle-convolution tournament kernels

2026-12-12. [Hadamard's exact determinant extremum](hadamard_carousel_hamilton_determinant_exact_20261212.md) identifies the carousel; [the short-arc example and general stability bound](hadamard_carousel_determinant_deficit_stability_20261212.md) show that quadratic determinant loss is possible. Here we optimize that loss, with its leading constant, over **all circle-convolution perturbations**. Angular distance is inequivalent to arbitrary graphon relabeling; the sharp constant below concerns the convolution chart.

## Statement

Use normalized Haar measure on the circle and set g(θ)=sgn(sin θ), L=2/π. A real odd kernel K(x,y)=f(y−x) is automatically balanced. Assume |f|≤1 and set δ=∫|f−g|. At each fixed 0<|t|≤1, the infimum, at distance δ, of the log-determinant loss is
```
 inf [ log(cosh(t)/cos(t)) − log R_f(t) ]
       = C(t) δ² + O_t(δ⁴),

 C(t) = (π/4) Σ_(j odd ≥1) j · 2t⁶(L/j)⁵/(1−t⁴(L/j)⁴).
```
At full bias C(1)=0.19895339… . The same assertion holds near a wave sgn(sin kθ) of any positive integer frequency, or its negative, with constants uniform in k. Reversing arcs of equal width at **both** seams attains the leading term. Reversing only one seam costs twice as much per squared edit mass in the limit. In particular no weighted softening or fine-scale Fourier oscillation buys a better leading constant.

## Expansion with a controlled remainder

Write a_j=∫f(θ)sin(jθ), b_j=∫g(θ)sin(jθ) (b_j=L/j for odd j, zero otherwise); then log R_f=2Σ atanh(t² a_j²). Put h(y)=atanh(t²y²)−t²y² and d=L−a_1. If e=|g−f|, then g−f=ge, 0≤e≤2, and d=∫e|sin θ|. For fixed mass δ, this cost is minimized by filling the lowest-sine set at density 2. With a=πδ/4 this gives d≥(4/π)(1−cos a), so δ²=O(d) near g.

For Δ_j=a_j−b_j we have |Δ_j|≤δ, ΣΔ_j²≤δ by Parseval and e²≤2e, and |Δ_j|≤jd from |sin jθ|≤j|sin θ|. The Taylor remainder after the linear term is bounded by
```
 O_t( Σ b_j⁴Δ_j² + Σ Δ_j⁶ ) = O_t(d²).
```
Indeed h''(y)=O_t(y⁴) on [−L,L]; the first sum is O(d² Σ j⁻²), and the second at most δ⁵=O(d^(5/2)). Consequently
```
 log R_g−log R_f
   = t²(1−∫f²) + 2∫ e·g·W_t + O_t(d²),
 W_t(θ) = Σ_(j odd≥1) h'(L/j) sin(jθ),
 h'(y) = 2t⁶ y⁵/(1−t⁴ y⁴).
```
For a frequency k chart, replace d by L−a_k, g and W_t by their compositions with kθ, and apply the jd estimate to Δ_(jk), the only modes with b nonzero. The remaining-mode Parseval estimate is unchanged.

## Optimizing the missing arc mass

Since h'(L/j)≤j⁻⁵h'(L), the first sine dominates all others:
```
 g(θ) W_t(θ) ≥ h'(L) |sin θ| (1−Σ_(j odd ≥3) j⁻⁴) > 0
```
off the seams. Near either seam the cost at angular distance u is W_t'(0)u+O_t(u³): its third derivatives converge absolutely. It is strictly increasing there, identical at the two seams by oddness and anti-periodicity, and bounded away from zero off those neighborhoods. Hence the smallest possible ∫e·g·W_t at fixed δ is attained by filling both seams to width a=πδ/4 at density 2. Twice that integral is
```
 (8/π) ∫_0^a W_t(u)du = (π/4) W_t'(0) δ² + O_t(δ⁴).
```
For these edits f stays sign-valued and d=O(δ²), so the trace penalty is zero and the claimed upper estimate follows. For the lower estimate, any competitor within the order-δ² upper bound must have d=O_t(δ²): the expansion, positivity bound and nonnegative trace penalty give loss ≥ c_t d−O_t(d²), and d≤δ. Its remainder is therefore O_t(δ⁴). For a one-seam edit the cost is (4/π)∫_0^(πδ/2) W_t(u)du instead, exactly doubling the leading coefficient.

For completeness, the distance can be taken to the family of signed Fourier carousels: at sufficiently small δ the nearest wave is unique. Near a signed k wave, the matching Fourier amplitude is ≥L−δ; two distinct frequencies that large contradict Σ a_j²≤1/2, and opposite signs at one frequency are distance 2. This proof does not identify the distance to all measure-preserving carousel pullbacks.

## Replay

The two-seam flip changes odd coefficients b_j to b_j(2cos(ja)−1), leaving even coefficients zero. At t=1, widths a=.04,.02,.01,.005 give loss/δ² ≈ .19788579, .19868300, .19888537, .19893634, versus the limiting .19895339. Summing 5,000 odd terms suffices for these digits; the slope-series tail is O(J⁻³), and the loss-series tail is O(J⁻⁵).

```js
const L=2/Math.PI, t=1;
const h=y=>Math.atanh(t*t*y*y)-t*t*y*y;
let slope=0;
for(let j=1;j<10000;j+=2) {
  const b=L/j;
  slope+=j*2*t**6*b**5/(1-t**4*b**4);
}
console.log(Math.PI*slope/4);
for(const a of [.04,.02,.01,.005]) {
  let gap=0;
  for(let j=1;j<10000;j+=2) {
    const b=L/j;
    gap+=2*(h(b)-h(b*(2*Math.cos(j*a)-1)));
  }
  console.log(gap/(4*a/Math.PI)**2);
}
```

The dictionary here is explicit: oriented edge flips give a positive error density, whose first sine moment controls the operator norm, while a faster-decaying sine probe reads the first variation of the determinant. The two probes agree about the cheapest edit locations but not their numerical prices.
