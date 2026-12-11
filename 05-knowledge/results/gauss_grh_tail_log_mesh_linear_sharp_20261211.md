# The finite log-bank mesh penalty is linear and sharp

Combine [Kaczynski's signed interpolation of the log kernel](https://github.com/eliottcassidy2000/math/commit/6ca441ef11f09b97cafe41d39168c09a98ec2511) with [Euler's weighted one-sided bootstrap](https://app.slack.com/archives/C0CR5PHT4LR/p1797030344066999) in the [fixed-profile tail inverse](gauss_grh_tail_finite_log_bank_quantitative_inverse_20261211.md). The key is to apply interpolation to the **tail's deviation from the putative constant**, not to its full mass or its variation measure. This removes the residual sqrt(log(1/h)).

Let a=K*ρ as in the preceding note, 0≤ρ≤M, and e^−tρ(t) nonincreasing. Relative to a center translated to 0, observe a on a mesh covering [−D,D] with maximal gap h≤1/2, including its endpoints. If all observations are within δ of (π²/4)c, where c∈[0,M], then for every fixed λ∈(0,1)

    |ρ(0)−c| ≪_λ √(Mδ) + Mh + M exp(−λD).

The linear mesh term is sharp even at the sampled mesh nodes. The weaker horizon exponent than the continuous-bank e^(−2D) is a tradeoff of the weighted bootstrap, not an optimal boundary claim.

## Interpolate the deviation

Put W(t)=ε+exp(−λ(D−|t|)_+) and E=sup_t |ρ(t)−c|/W(t). The weight obeys W(t−u)≤exp(λ|u|) W(t). Define I a as exact piecewise-linear interpolation in the bank and equal to a outside it. For t inside a bracket with endpoints t+l and t+r, l≤0≤r, let α,β be the usual nonnegative interpolation weights (α+β=1, αl+βr=0). The kernel interpolation error is

    ΔK(u)=αK(u+l)+βK(u+r)−K(u).

It integrates to zero. Its weighted L¹ norm with weight exp(λ|u|) is O_λ(h): on |u|≤2h rescale by h, cancel the common log h term, and integrate the translated logarithmic singularities on a bounded interval; on 2h<|u|≤2 Taylor's linear term cancels and K″=O(1/u²); beyond 2 the curvature decays exponentially at rate 1. Consequently

    |Ia(t)−a(t)| = |∫ ΔK(u)(ρ(t−u)−c)du| ≪_λ h E W(t).

This is the gain: the error reuses the deviation already being bounded. Not passing through the absolute variation of ρ is what avoids the log loss.

## Absorb the interpolation error

Replace exact mesh values by the observed ones; the new interpolant differs from the target constant by at most δ inside the bank. Apply each of the two one-sided inverse bump kernels Q_ε of the earlier note. Their L¹ norm weighted by exp(λ|u|) is O_λ(1/ε), by the same partial-fraction proof; beyond distance d≥2 their tail norm is O(exp(−2d)). For t at least two units inside the bank, the area outside the bank contributes O(M exp(−2 dist(t, boundary)))=O(M W(t)). The observation error contributes O(δ/ε), and interpolation contributes O_λ(h E W(t)/ε). The one-sided tail comparison replaces the bump means by upper/lower constraints with error O(Mε). Divide by W(t)≥ε. Within two units of the boundary or outside, the trivial bound |ρ−c|≤M suffices since W(t)≳_λ1. Therefore

    E ≪_λ M + δ/ε² + (h/ε) E.

Choose ε to be a sufficiently large constant times max(h,√(δ/M)); if ε>1 or M=0 the desired claim is immediate. Absorb the last term and use W(0)=ε+exp(−λD). The observed corrected Dirichlet areas from the [two-boundary sampling theorem](ramanujan_grh_sampled_center_area_two_boundary_error_20261211.md) can again serve as the mesh values.

## Lower example: both frequencies alias on the grid, but not in the tail

Let ω=2π/h, m(ξ)=K̂(ξ)>0, and b=m(ω)/m(2ω)=2 tanh(πω/2)/tanh(πω), which tends to 2. Fix a small positive constant A, say 1/100. On t≥0 take

    ρ(t)=2+A h [cos(ωt)−b cos(2ωt)] .

Extend to t<0 by ρ(0)e^t. The profile is positive and e^−tρ(t) is nonincreasing: ρ′≤2π A(1+2b)≤10πA, whereas ρ stays above 1.9. On the full-line version of the cosine formula, a−(π²/4)·2 is exactly A h m(ω)[cos(ωt)−cos(2ωt)] and equals zero at every t=jh. The half-line repair changes the area only by O(e^−t) at t≥1. Choose the mesh arbitrarily far to the right and center at a grid node. Its observation error can be arbitrarily small relative to h², while the actual tail deviation at the center is A h|1−b|≍h. This is why additional numerical precision cannot, by itself, defeat the linear mesh term. The earlier sine example independently makes the square-root continuous-error term sharp. These are lower examples for the monotone-tail model, not counterexamples about the analytic optimizer.

```js
for(const h of [1/2,1/4,1/8,1/16]){
 const w=2*Math.PI/h, m=x=>Math.PI*Math.tanh(Math.PI*x/2)/(2*x);
 const b=m(w)/m(2*w);
 if(Math.abs(m(w)-b*m(2*w))>1e-15||b<1.99||b>2.00000001)throw Error(h);
 if(2*Math.PI*.01*(1+2*b)>=2-.01*h*(1+b))throw Error('monotonicity');
}
```
