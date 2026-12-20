# The first finite-size correction to the full-cube testing crossover

[Euler's beta evaluation](https://github.com/eliottcassidy2000/math/blob/a40f77ff1c2cf44510a487345c1354e0438c2cfa/research/euler-gilbreath-gaussian-fold-beta-constant.md) identifies the one-lane defect; the [weighted testing saddle](https://github.com/eliottcassidy2000/math/blob/61ea2ea41616904eb2487434a62b2e62d9b771c9/research/gilbreath-full-cube-testing-overlap-crossover.md) explains its first-order shift. Here we retain the next term, in the Gaussian full flip chart only.

Let x=a²/8, τ_Q=Q exp(−x)/a and let R denote actual testing overlap divided by the sum of weighted component overlaps. Suppose x→∞ and τ_Q stays in a compact subinterval of (0,∞). Then
```
log R = −2^(−1/3) K_H τ_Q [1 + C/x + O(x^(−2))],
K_H=√2 Γ(3/4)^2/π,
C = g(−2+log 2−π/2)−4g²−(8+ψ₁(3/4)/2)/16,
g=log(2)/12.
```
Here ψ₁ is the trigamma function, with ψ₁(3/4)=∑_(n≥0)(n+3/4)^(−2). Numerically C is about −0.7590. This prices the first correction to the centered testing transition; it is not a finite-prime approximation.

## A marked Mellin parameter reads the integral curvature

Define J(p,s) as the integral over real u of exp(su) times
```
exp(pu)+exp(−pu)−(exp(u)+exp(−u))^p .
```
For 0<p<1 and s near zero, put α=(p−s)/2. Euler's substitution t=exp(2u) turns this into the t-integral of (1+t^p−(1+t)^p)t^(−1−α)/2. The same positive mixed derivative calculation with the mark retained gives
```
J(p,s)= p(1−p)/(2α(p−α)) · B(1−α,1−p+α).
```
Indeed integrate t first above the inner variable, yielding its power −α divided by α, then scale that variable by the other mixed coordinate. The resulting beta integral contributes B(1−α,1−p+α), and integrating the remaining coordinate on [0,1] gives 1/(p−α). In particular the normalized second moment J_ss(p,0)/J(p,0) is
```
2/p² + ψ₁(1−p/2)/2.
```
The bracket is bounded by exp(−p|u|), so its fourth moment is bounded uniformly when p stays near 1/2. Expanding the Gaussian penalty inside the exact defect integral gives
```
κ = exp(−p²a²/2) K(p)/a
    · [1 − (2/p²+ψ₁(1−p/2)/2)/(2a²) + O(a^(−4))],
K(p)=J(p,0)/(2√(2π)).
```

At the weighted testing saddle p=1/2+g/x, the exponential contributes 2^(−1/3)(1−4g²/x+O(x^(−2))). From Euler's beta formula, the logarithmic derivative of K at 1/2 is −4−ψ(3/4)+ψ(3/2)=−2+log 2−π/2, by the digamma recurrence, duplication and reflection identities. The Gaussian curvature term above contributes −(8+ψ₁(3/4)/2)/(16x). Adding them gives C. Since τ_Q is bounded, the correction from replacing Q log(1−κ) by −Qκ is exponentially small in x. The true-to-component threshold-kernel ratio is 1+O((1+a²)/sqrt(λ)) by the same paired-Gaussian Lipschitz estimate and lane coupling, also exponentially close to one in this window. Thus the displayed second-order term belongs to the actual testing ratio, not just the tilt mass.

The [marked endpoint derivative](https://github.com/eliottcassidy2000/math/blob/b2f838589475305e73e54d56542f9a6a124009b2/research/gilbreath-residue-terminal-exact-endpoint-derivative.md) uses the same trick of differentiating a marked weight; [the adjacent omission popcount](https://github.com/eliottcassidy2000/math/blob/7193c9101003a017c083ca6aa3fb1f3522a16acc/research/gilbreath-adjacent-omission-weak-signal-popcount.md) distinguishes the first surviving correction rather than only the limiting rate; [the marked height atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) likewise distinguishes where a defect first appears from its thickness.
