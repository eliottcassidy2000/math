# An L² repair removes the logarithm from arbitrary balanced-clock deletions

For even n put M=binom(n,n/2). For any fixed 0<c<1 and all sufficiently large n, **every complement-closed set of at most c M/n forbidden balanced states** can be deleted while every surviving state has strictly positive probability and every proper-cut leakage is at most 1/(n−1), the optimal value. This improves the [overlap-tail row-sum guarantee](https://github.com/eliottcassidy2000/math/blob/a9c42d73907c70df5c19c55dd1c37d72c255890e/research/weil-balanced-clock-hypergeometric-tail-deletion-guarantee.md) by a factor of order log n. No matching sharp upper bound is asserted.

## Bound the compression spectrally, not row by row

Use the uniform probability measure on the balanced slice Ω. Let P project onto V, the span of 1 and pair reads. Let D_F be coordinate multiplication by the indicator of the forbidden batch, with density ρ. The primary [Filmus–Mossel slice hypercontractivity, §5.1, Lemma 5.2](https://www.cs.toronto.edu/~yuvalf/2slice.pdf#page=23), gives ||f||₄≤C||f||₂ on the balanced slice for degree at most two, with an absolute C. The space V consists of such restrictions (the harmonic representation does not increase the degree, by their Lemma 3.18). Hölder now gives
```
||D_F P f||₂² ≤ √ρ ||P f||₄² ≤ C² √ρ ||f||₂².
```
The compression P_F=D_F P D_F satisfies ||P_F||₂=||D_F P||₂² since P is an orthogonal projector. Thus h=||P_F||₂≤C²√ρ=o(1) at density c/n, uniformly over all possible holes, even if a few exceptional rows have much larger absolute row sum.

## Positivity uses L¹, not a bound on the largest coefficient

For 0≤λ≤1, let u(λ)=(I−λP_F)^−1 1_F on F and extend by zero. The spectral bound gives
```
||u(λ)||₂ ≤ √ρ/(1−h),      E|u(λ)| ≤ ρ/(1−h).
```
Use the [signed two-shore Gram bound](https://github.com/eliottcassidy2000/abstract-structures/blob/64f52c333970850e345f0490bcbf709bd368784a/abstract-concepts/balanced-clock-signed-gram-positive-continuation.md): K(s,t)=MP_(s,t)≥−b with b≤(1/2+o(1))n. If some coefficient first became zero along this continuous path, all coefficients would still be nonnegative at that λ. Its fixed-point equation would give u_i≥1−bρ/(1−h)≥1−c/2−o(1)>0, a contradiction. The density 1−(I−P)u(1) is therefore zero on F and at least 1−bρ/(1−h)>0 everywhere else. It retains exact pair reads and normalization and is complement-invariant.

Finally the [named higher-cut residual bound](https://github.com/eliottcassidy2000/math/blob/12dfe72aa75da8e830440af04a23429efebaeab9/research/weil-balanced-clock-batched-deletions-exact-cut-residual.md) gives ||(I−P)χ_S||∞≤1+O(1/n) for every even cut of size 4≤|S|≤n/2. Its mean changes by at most
```
(1+O(1/n)) ρ/(1−h) ≤ (c+o(1))/n .
```
The original uniform mean is O(1/n²). Since c<1, the proper-cut bound follows for all sufficiently large n, reducing complementary and odd cuts as usual. At this scale the limiting constraint of the proof is the higher-cut budget, not invertibility or mass positivity.

The structure is a composition of [overlap control](https://github.com/eliottcassidy2000/abstract-structures/blob/c8b73a60b9a03cf1f9b92e3802f539cb579f2d0f/abstract-concepts/balanced-clock-overlap-tail-deletion-guarantee.md) (replaced here by compression via hypercontractivity), [one-sided positivity](https://github.com/eliottcassidy2000/abstract-structures/blob/64f52c333970850e345f0490bcbf709bd368784a/abstract-concepts/balanced-clock-signed-gram-positive-continuation.md), and [named higher-cut control](https://github.com/eliottcassidy2000/abstract-structures/blob/2191128cddc734e738f1fdd2a336378e60a81c8a/abstract-concepts/balanced-clock-named-cut-residual-projection.md). These are logically distinct. This asymptotic applies to the balanced finite-grid model; it does not solve the deletion threshold or an arithmetic divisor problem.
