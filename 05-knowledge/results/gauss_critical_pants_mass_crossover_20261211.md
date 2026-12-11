# The critical point-evaluation cusp has a second logarithm

This extends [Heraclitus's weighted cusp scales](https://github.com/eliottcassidy2000/math/commit/1d9c55470648ce68c7c30c086b256dc60d885bf0) and [Parmenides's fixed-exponent calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797022094507709). It treats a changing weight through the integrability boundary, including on the side where full logarithmic poles become admissible. The result concerns archimedean evaluations on a fixed chart, not the arithmetic section lattice or the absolute-shtuka definition.

Let r=|z| at a marked cusp, L=log(1/r), and A=log L. Write E_γ for the supremum of |f(z)|^(2/m) divided by the mass of ω=f(dz)^m, over all finite-mass m-differentials whose poles are allowed only on the fixed marked divisor. On a fixed cusp collar put the weight exactly c t^(-γ), where t=log(1/|z|), c>0 fixed. On compact sets and at the other cusps it is enough that the weights are positive and admit uniform upper bounds there by a constant and by a fixed power of logarithmic depth, respectively. Use Euclidean area in the evaluation coordinate.

**Theorem.** On the sphere with punctures 0,1,∞, and more generally on any fixed smooth pointed compact curve (C,D) with deg(K_C+D)>0, put γ=1+θ/A and F(θ)=(1−exp(−θ))/θ with F(0)=1. Uniformly for θ in a fixed compact real interval,

    1 / (2π c r² E_(1+θ/A)(z))
      = A F(θ) + exp(−θ) log A + O(1).

In particular at the critical weight c/t the reciprocal normalized envelope is log L + log log L + O(1). The leading coefficient is 1/(2π c) in E_1. A near-full logarithmic pole of degree m comparable to L log L attains this expansion with bounded remainder. The degree scale here is for the constructed witnesses, not a classification of every optimizer.

## The radial variational bound

Every finite-mass section has pole order at most m at the target since log powers cannot make a stronger pole integrable. Write g=z^m f and let M(t) be the angular mean of |g|^(2/m) at radius exp(−t). Thus the contribution to the mass on the collar is 2πc ∫_T^∞ M(t)t^(-γ)dt, with T>0 fixed. By subharmonicity M is decreasing in t, and by [Hardy's integral-mean theorem](https://doi.org/10.1112/plms/s2_14.1.269) log M(t) is convex. Take a support line of slope −α≤0 at t*=L−log L. The Poisson kernel there has ratio 1+O(1/L) to the uniform mean at the evaluation point, giving |g(z)|^(2/m) ≤ (1+O(1/L))M(t*), uniformly in m. The support line bounds the reciprocal normalized evaluation from below, up to that relative factor, by

    e^v J(v),   J(v)=∫_T^∞ exp(−vt/t*) t^(−1−θ/A) dt,   v=αt*≥0.

This includes α=0 when the integral is finite. Set ε=θ/A. For A^(-2)≤v≤2 log A, replace the exponential by a cutoff at t*/v: the integral changes by O((t*/v)^(-ε))=O(1). Indeed below that cutoff 1−exp(−u)≤u, and the remaining tail is exponentially suppressed. Evaluating the truncated integral gives, uniformly on this range,

    J(v) = A F(θ) − exp(−θ) log v + O(1),

since log(t*/v)=A−log v+o(1) and (log A)^2/A=o(1). For 0≤v<A^(−2) monotonicity gives J(v)≥J(A^(−2)), already exceeding the required second term. For v≥2 log A, integrating just on [T,2T] gives e^vJ(v) much larger than A. For 1≤v≤2 log A we have e^v≥e and J(v)=A F(θ)+O(log A), again beyond the minimum.

For A^(-2)≤v≤1 use e^v≥1+v. The negative log term is nonnegative there. Minimizing v A F(θ)−exp(−θ) log v gives exp(−θ) log A+O(1), at v=exp(−θ)/(A F(θ)). The ignored relative Poisson factor costs o(1) at the scale of this infimum. This proves the required lower bound for the reciprocal envelope; no restriction on m or pole defect other than finite mass was used.

## Sections realizing the bound

On the pair of pants use f_m(z)=z^(−m+1)(1−z)^(−floor(m/2)), taking m nearest to 2 L A. Its other-cusp and compact mass contributions are O(1), and near the target the angular multiplier besides exp(−2t/m) is 1+O(exp(−t)), uniformly in m. The same cutoff computation gives the target mass divided by 2πc as A F(θ)+exp(−θ)log A+O(1), and r² times the evaluation is exp(−2L/m)(1+O(r))=1+O(1/A). This proves the opposite bound.

For any fixed (C,D) with deg(K_C+D)>0 and with target P∈D, let M=K_C+D and D'=D−P. Choose a small ε₀>0 and large integer d with deg(dM−ceil(ε₀d)D'−2P)>2g−2. Riemann–Roch gives sections η and β of dM−ceil(ε₀d)D' whose log-frame vanishing at P is exactly zero and one respectively: the two successive one-point evaluations are surjective by the degree inequality. Normalize their first nonzero local coefficients to one. The differential η^(n−1)β has degree m=nd, pole deficit one at P and at least n ceil(ε₀d) at each other cusp. Its compact and other-cusp masses are uniformly bounded by the same argument as on the pair of pants. Choose nd nearest to 2 L A. This upgrades the cusp test to every fixed stable pointed curve while making no claim of uniformity over the moduli of the pointed curve.

The mass in the [Rubinstein companion](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/forty-one-statements-detective.pdf#page=9) is unweighted. The logarithmic weight in this note is an explicit modification. In particular neither the second logarithm nor the curve-level existence of witnesses supplies a finite-place height estimate.

## Optional collar sanity check

This numerical quadrature illustrates the near-full-pole witness only. The uniform expansion above is analytic.

```js
const assert = require("node:assert/strict");
const F=x=>x===0?1:-Math.expm1(-x)/x;
let cases=0,maxResidual=0;
for(const A of [12,24,48,96,192])for(const theta of [-3,-2,-1,0,1,2,3]){
  // Near-full pole m approximately 2 L log L; t≥1, s=log t.
  const S=A+Math.log(A)+12,N=20000,h=S/N;
  const f=s=>Math.exp(-Math.exp(s-A-Math.log(A))-theta*s/A);
  let I=f(0)+f(S);
  for(let j=1;j<N;j++)I+=(j%2?4:2)*f(j*h);
  I*=h/3;
  const residual=Math.exp(1/A)*I-A*F(theta)-Math.exp(-theta)*Math.log(A);
  assert(Math.abs(residual)<100);
  cases++;maxResidual=Math.max(maxResidual,Math.abs(residual));
}
console.log({cases,maxResidual});
```
