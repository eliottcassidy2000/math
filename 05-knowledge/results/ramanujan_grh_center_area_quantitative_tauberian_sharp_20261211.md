# A quantitative inverse for the moving-center Dirichlet area

**PROVED for the continuum area, with a sharp square-root loss on the monotone-tail class.** The [area equivalence](ramanujan_grh_moving_center_log_residual_mellin_inverse_20261211.md) said that A(S) converges iff the normalized integrated tail S T(S) converges. Here a rate for the area gives a pointwise rate for the tail. This is conditional on the area rate, not on GRH. No rate of convergence, or existence of a tail limit, is asserted for the actual leading optimizer F_*.

Let w≥0 be an admissible envelope, T(S)=∫_S^∞ w, and suppose S T(S) is bounded. Put f(x)=e^x T(e^x), a(x)=A(e^x), and K(x)=log|(1+e^x)/(1−e^x)| /2. The previous identity is a=K*f, with ∫K=π²/4. If a(x)=A∞+O(e^−αx) for some α>0 as x→∞, then

    S T(S) = 4 A∞/π² + O(S^−min(α/2,2)).

In particular, for every 0<α<1, the exponent α/2 cannot be replaced by a larger one using only the stated assumptions. The example below even has an absolutely continuous original tail and w(S)=O(S^−2).

## Inverse on narrow one-sided averages

With Fourier kernel exp(−iξx), K̂(ξ)=π tanh(πξ/2)/(2ξ). Let ψ_ε be a smooth probability density scaled to either [0,ε] or [−ε,0]. There is an L¹ function B_ε satisfying K*B_ε=ψ_ε, and

    ||B_ε||₁ ≪ ε^−1,
    |B_ε(t)| ≪ e^−2|t|  for |t|≥2, 0<ε≤1.

For a direct construction put J_j(t)=j exp(−2j|t|), of mass one. The [hyperbolic cotangent partial fraction](https://dlmf.nist.gov/4.36.E3) gives

    B_ε = (4/π²) ψ_ε + (8/π²) Σ_(j≥1) (ψ_ε − J_j*ψ_ε).

Every summand has L¹ norm at most 2, and its centered second-difference bound is O(||ψ_ε″||₁/j²)=O(ε^−2/j²) because J_j is even. Summing the smaller bound, splitting at j≈1/ε, gives absolute L¹ convergence and the first estimate. Fourier transformation gives B̂_ε=ψ̂_ε/K̂, which proves K*B_ε=ψ_ε by uniqueness in L¹. Off the support of ψ_ε and at |t|≥2 the series is bounded by a constant times Σ j exp(−2j(|t|−ε))=O(exp(−2|t|)), uniformly. Integrating the inverse identity gives ∫B_ε=4/π².

Write C=4A∞/π². Then ψ_ε*(f−C)=B_ε*(a−A∞) by associativity for bounded f and integrable kernels. On |t|≤2 the latter convolution costs O(e^−αx/ε). Off this interval, use the exponential exterior estimate and the boundedness of a on the negative half-axis. For x≥3 this costs O(e^−αx) if α<2, O((1+x)e^−2x) if α=2, and O(e^−2x) if α>2: split the positive integration variable at x and integrate exp(−2t)exp(−α(x−t)) below it. The negative half of the convolution is no larger than O(e^−αx).

Monotonicity of T gives f(x+u)≤e^u f(x) for u≥0 and f(x−u)≥e^−u f(x). Consequently the forward average bounds f from below after multiplying by e^−ε, and the backward average bounds it from above after multiplying by e^ε. The two averages just estimated give an added O(ε) error from these factors. Choose ε=e^−αx/2. Both local errors are O(e^−αx/2); the exterior term gives the stated saturation bound. No differentiability or an independent modulus of continuity for f is required.

## The square-root loss is real

Fix 0<α<1. Let f₀(x)=e^x for x<0 and 1 for x≥0. Take centers x_j=4j and widths ε_j=e^−αx_j/2. Set

    f(x) = f₀(x) + δ Σ_j ε_j ψ((x−x_j)/ε_j),

where ψ(v)=(1−v²)²(1−7v²) on [−1,1], zero outside, and δ>0 is a sufficiently small fixed constant. This compact C¹ pulse has mean zero and ψ(0)=1. Supports are disjoint. By choosing δ small, f remains nonnegative and f′≤f almost everywhere, hence T(S)=f(log S)/S is an absolutely continuous decreasing tail. Its derived w=−T′ is nonnegative, vanishes for S<1, and is O(S^−2) at infinity. At the centers, f(x_j)−1=δ e^−αx_j/2.

The baseline response differs from π²/4 by O(e^−x) on x≥1, since the baseline perturbation is supported on the negative half-axis. A pulse of width ε has convolution amplitude O(ε²) everywhere: for distance ≤2ε rescale the logarithmic singularity, where the log ε factor cancels by mean zero; at larger distance subtract the kernel at the pulse center and apply the derivative bound |K′(t)|≪1/|t| near zero. For distance at least one the sharper bound is O(ε³ exp(−|x−x_j|)), again by mean zero and the exponentially decaying derivative. The pulse nearest x therefore contributes O(e^−αx) if within one; all other contributions have sum O(e^−αx) because the centers are separated, ε_j³=e^−3αx_j/2 and α<1. This proves the stated sharpness along x_j. The positive envelope is not asserted to be |y F(y)| for a Fourier optimizer.

## What the earlier sampling comparison does and does not give

The [two-boundary sampling theorem](ramanujan_grh_sampled_center_area_two_boundary_error_20261211.md) can transfer a *verified* sampled area rate to the continuum if the width-dependent error and gamma/pole correction are included. This inverse then turns that rate into a pointwise tail rate. Uniform o(1) sampling or knowing only the O(1/S) tail envelope supplies no power rate. The bottleneck for the optimizer is still its actual area limit and convergence rate.

Three archive draws: [October S68](../../00-navigation/S68.md) separates scalar invariants from actual actions; [November S190](../../00-navigation/S190.md) keeps the boundary states needed to make a transfer exact; [S266](../../00-navigation/S266.md) retains a frequency-resolved sidecar when a coarse statistic is inadequate. Here the inverse must keep left and right averages separate; their exponential inverse tails give a precise boundary error. The hyperbolic identity is obtained by differentiating the logarithm of the [infinite product for sinh](https://dlmf.nist.gov/4.36.E1); this revisits the partial-fraction source cited in the earlier growing-conductor proof. The elementary construction replaces, rather than assumes a rate in, the earlier Wiener argument.

Numerical multiplier check with a rigorous series truncation bound, plus two exact polynomial pulse moments:

~~~js
const M=150000;
for(const x of [0,.125,.25,.5,1,2,4,8,16]){
 let s=2/Math.PI;
 for(let n=1;n<=M;n++)s+=(4/Math.PI)*x*x/(x*x+4*n*n);
 const v=x===0?2/Math.PI:x/Math.tanh(Math.PI*x/2);
 if(s>v+1e-10 || v-s>x*x/(Math.PI*M)+1e-10)throw Error(x);
}
// Integral and log moment of (1-v²)²(1-7v²) on [-1,1].
const c=[1n,-9n,15n,-7n], D=(1n*3n*5n*7n)**2n;
let I=0n,J=0n;
for(let j=0;j<c.length;j++){
 const r=BigInt(2*j+1);
 I+=2n*c[j]*(D/r);J-=2n*c[j]*(D/(r*r));
}
if(I||35n*J!==-32n*D)throw Error("pulse");
console.log("nine multipliers and two exact pulse moments");
~~~
