# Exact worst-prior information loss in one deadline output bin

This answers the **output** version of the [deadline compression problem](https://github.com/eliottcassidy2000/math/blob/7950b51b143483a14bbac97cb564f79259378c62/research/gilbreath-deadline-output-uniform-prior-compression.md) in the one-bin model. It differs both from [a new prior on a smaller menu](https://github.com/eliottcassidy2000/math/blob/e73337bf26ef264e99e4cd217b6c895ae9abd841/research/gilbreath-deadline-capacity-sparse-menu.md) and from [coarsening the deadline input itself](https://github.com/eliottcassidy2000/math/blob/9f14828c8d9c7a12fed66799c533db8b00f15ff9/research/gilbreath-deadline-fixed-prior-compression-exact-minimax.md).

Assume all deadline masses Q are in [a,b], with a>0 and b>a. Given Q, the suffix observation U is uniform on [0,Q]. The coarsened output only reports whether U<a or U≥a. Reporting the exact U on the lower part is equivalent, because conditional on U<a it is uniform on [0,a], independently of Q. Set r=b/a−1. **The maximum of I(Q;U)−I(Q;1_{U≥a}) over all input priors is exactly r exp(−ℓ), where**

    log(1+ℓ)=1+r exp(−ℓ).

The positive root is unique. In particular, for a small log width δ=log(b/a), the loss is **exp(1−e) δ+O(δ²)** nats, with coefficient about 0.179374. Both directions of the optimization concern the same prior before and after coarsening. This is not the δ²/24 menu-capacity loss.

## Reduction to a survival function

Normalize T=(Q−a)/(b−a), and let π be its law on [0,1]. Inside the bin, V=(U−a)/(b−a) has conditional density r/(1+rT) on [0,T]. The outside part cancels from the conditional information loss. Reweight π to the probability law μ by

    μ(dt)=A^(-1) π(dt)/(1+rt),    A=∫ π(dt)/(1+rt).

Write m=E_μ T; then A=1/(1+rm). The posterior law of T conditional on landing inside is t μ(dt)/m; the conditional density of V is S(v)/m, where S(v)=μ([v,1]). Given T and a hit, V is uniform on [0,T]. Applying the exact KL identity to this mixture, and multiplying by the hit probability rAm, gives total loss

    r F(S)/(1+rm),
    F(S) = −∫_0^1 S(v) log S(v) dv − E_μ[T log T] + m log m,
    m = ∫_0^1 S(v) dv.

The boundary m=0 has zero loss; the conventions 0·log 0=0 apply. A Fubini calculation using (v log v)′=1+log v rewrites the integrand as −S log S−(1+log v)S. At fixed m in (0,1), strict pointwise concavity with one Lagrange multiplier maximizes it uniquely almost everywhere at S(v)=min(1,c/v), where c∈(0,1) is determined by m=c(1−log c). One may prove this without an Euler–Lagrange assumption: the derivative of the integrand at the candidate is constant where S<1 and at least that constant where S=1. The concave tangent inequality then integrates to a nonpositive difference for every competitor of the same mass. The candidate is a genuine survival function, not a relaxation.

## Scalar maximization and the law attaining it

Let ℓ=−log c. Evaluating the elementary two-piece integral gives F=cℓ²+m log m. Its derivative as a function of m is log(1+ℓ)−1, and m F′−F=−c. Hence the derivative of the loss has the sign of log(1+ℓ)−1−rc. That expression increases strictly with ℓ, crosses zero once, and ℓ decreases as m increases. The endpoints yield zero. At the unique critical point, rF/(1+rm)=rF′=rc, giving the formula.

The extremizing μ has density c/t² on (c,1) and an atom c at 1. The original extremizing prior is π(dt)=(1+rt) μ(dt)/(1+rm), not μ. For r=1 the root is 2.0800013683 and the exact loss is about 0.1249300413 nats, versus the uniform reconstruction bound r/e≈0.368 on this bin. For r→0, ℓ→e−1 and r=δ+O(δ²). Finite priors on a successively finer grid approach this value: weak convergence gives pointwise convergence of survival functions outside the atom, the integrand is bounded, and t log t is continuous at zero.

A numeric smoke test compared the two scalar expressions for r=0.001, 0.01, 0.1, 1, 5 and 20 to floating-point precision. This is not needed for the variational argument.

## Carriers and archive parallels

- The [tournament spectral-simplex audit](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/01-canon/theorems/THM-134-schur-concavity-dichotomy.md) motivates checking the allocation variables: here strict concavity is in the reweighted survival function and does not predict a flat prior.
- The [signed endpoint cocycle](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/01-canon/theorems/THM-2162-signed-endpoint-cocycle-and-bv-component-split.md) motivates separating the exact outside cancellation from the single interior bin that pays an error.
- The [Keller interpolation audit](https://github.com/eliottcassidy2000/math/blob/cfaf5f7f1612ce8d3755df5266a8f3a55f06f195/01-canon/theorems/THM-3525-level-five-degree243-separability-and-discriminant-square-class.md) distinguishes retention of a statistic from recovery of marked coordinates: the bin hit is retained exactly here, but the conditional shape is not.

This is the optimal same-prior loss for **one** output bin containing the full input range, under the nested suffix model. With several bins, the later deadlines contribute to earlier outputs and jointly constrain the maximizing prior; the formula is not asserted to solve that coupled problem. It supplies no law on actual prime-gap heights.
