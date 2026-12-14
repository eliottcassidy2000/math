# A sharper sparse end of the Poisson residue crossover

This note concerns the [Poisson-weighted Gaussian limiting profile](https://github.com/eliottcassidy2000/abstract-structures/blob/e4b0b6fdaab6d74c745ddc2bfffb7b64bb6fad95/abstract-concepts/gilbreath-wheel-dyadic-endpoint/critical-poisson-profile.md) as a function of its fiber intensity λ. It does not establish a uniform error bound for finite ranks or any asymptotic for actual prime residues. Let
```
S_λ = λ^(-1) Σ_(u in Π_λ) φ(u),   F(λ)=E|S_λ−1|/2,
```
for a rate-λ Poisson process on R and standard normal density φ. The profile is strictly decreasing and continuous. On its sparse side the missing distance has an expansion sharper than the leading single-hit estimate. For 0<λ<φ(0), define r by φ(r)=λ, and t=2 barΦ(r). Then
```
1−F(λ) = 1−exp(−2λr) + exp(−2λr)[t+O(t²)],
```
with the signed error in the brackets between −t²/2 and 0. In particular,
```
1−F(λ) = 2λ(r + r^(-1) − r^(-3) + O(r^(-5)))  as λ→0.
```

## Sparse calculation with controlled clipping

Campbell's first moment gives E S_λ=1, so overlap with the flat law is E min(S_λ,1). If there is a point in [−r,r], a single contribution is at least one and overlap is exactly one. Otherwise the outside process is independent and unaffected, with contributions x_u=φ(u)/λ≤1 and total T of mean t. To bound the error from replacing min(T,1) by T, use
```
(T−1)_+ ≤ Σ_(u<v) x_u x_v .
```
For finite lists this is the first two Bonferroni terms for the union of independent events of probabilities x_u: the union probability is at most one. Take increasing bounded windows to pass to the Poisson sum. The expected unordered-pair sum is t²/2 by the Poisson second factorial moment. The chance of an empty central interval is exp(−2λr), proving the first formula. Integration by parts gives barΦ(r)=φ(r)(r^(-1)−r^(-3)+O(r^(-5))). The corrections from exp(−2λr) versus its linear expansion are O(λ²r²), which is smaller than λ/r^a for every fixed a. This gives the displayed second-order expansion and, by further integrations, the full asymptotic series in inverse odd powers of r after the leading r term.

## Strictness under thinning

For 0<λ₁<λ₂, thin a rate-λ₂ process independently with probability λ₁/λ₂. Conditional on the larger configuration, the expectation of S_λ₁ is S_λ₂. Hence Jensen gives F(λ₁)≥F(λ₂). Strictness holds: on an event of positive probability some fixed compact interval carries points whose retained weights alone sum above one (take enough points near zero); keeping all those points has positive conditional probability. For almost every larger configuration, discarding all points in a sufficiently large compact interval has positive conditional probability and its entire unthinned weighted tail can be made less than one. Thus on the former positive-probability event the conditional thinned sum takes values on both sides of one with positive probability, giving strict Jensen for |x−1|. A coupling by superposition, together with E S_λ=1, gives E|S_λ₁−S_λ₂|≤2(λ₂−λ₁)/λ₂, and continuity follows.

The sparse correction quantifies what the sites just outside the single-hit threshold contribute. The [parallel Gaussian endpoints calculation](https://github.com/eliottcassidy2000/abstract-structures/commit/3dda7c93e762faf43518791438f69883f9b6db99) gives the leading sparse and dense terms. This correction uses Poisson factorial moments; it does not transfer to the [marked wrapped-Gaussian block-boundary profile](https://github.com/eliottcassidy2000/abstract-structures/commit/f2734d45dfa69b6130f65230fd08fb716f58935e).
