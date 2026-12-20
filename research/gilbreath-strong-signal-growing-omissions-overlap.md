# Uniform strong-signal overlap for a growing omission count

[Euler's separated-shift law](https://github.com/eliottcassidy2000/math/blob/250f56eb90b7451f64443c552c1d28cd2333546b/research/euler-gilbreath-finite-omission-strong-signal.md) gives the fixed-j asymptotic. The same comparison can be made uniform in the Gaussian experiment when j grows. A named weight-enumerator correction quantifies when the signed shifts still contribute essentially disjoint overlap.

Let C=C(Q,j) be the flip code on the least dyadic chart Q≥j (for j≥1), K=2^j, c=log K, σ=√(3λ). Define
```
S = K Φ(−σ/2−c/σ) + Φ(−σ/2+c/σ).
```
This is the sum of the individual weighted component overlaps. For T_j the actual testing TV of the mixture,
```
0 ≤ 1−(1−T_j)/S
   ≤ √3 Σ_{h∈C, h≠0} Φ(−sqrt(λ wt(h)/(2Q))).
```
The left inequality is just the cap-of-a-sum bound; the right may be capped at one. The exact C weight enumerator from the [Pascal recursion](https://github.com/eliottcassidy2000/math/blob/5d166ace89017e7dfbb9ebf5020e5aa68fdfec45/research/shannon-gilbreath-dyadic-terminal-parity-audit-law.md) supplies a code-specific error. A simple universal bound is O(((1+e^(−x))^Q−1)/sqrt(x)) with x=λ/(4Q). In particular λ/(4Q)≥log Q−O(1) suffices when Q→∞. More generally x→∞ and Qe^(−x)≤(1/2−η)log x suffice for any fixed η>0.

## Cap the minimum without losing a Gaussian prefactor

Two shifts μ,ν have equal norm σ, separation d, and likelihoods F,G that include the same 1/K weight. Under the normal reference let H=√(FG) and Δ=log F−log G. Then
```
min(1,F,G)= H^(1/2) exp(−|Δ|/4) exp(−|log H−|Δ|/2|/2).
```
The H^(1/2)-tilt has mass exp(−c/2−3λ/8−d²/32). Under its normalized measure, Δ~N(0,d²) and is independent of log H, which has mean −c−d²/8 and variance s²=3λ−d²/4≥λ. Independence uses equal norms; s²≥λ uses the common paired coordinate.

Write I_s(u)=E exp(−|N(u,s²)|/2). This is even and nonincreasing for u≥0 (integrate symmetric centered interval probabilities). Also I_s(u)≤(σ/s) I_σ(u) by direct pointwise comparison of normal densities at the same mean. Conditional on Δ, the last factor in the identity is bounded in mean by √3 I_σ(c). The remaining tilted factor is E exp(−|N(0,d²)|/4)=2 exp(d²/32) Φ(−d/4). Therefore the pairwise capped overlap is at most 2√3 Φ(−d/4) times the exact weighted single overlap, whose own half-tilt is exp(−c/2−3λ/8) I_σ(c). Sum unordered pairs and use that each nonzero code difference occurs K/2 times, with d²=8λ wt(h)/Q. This gives the stated inequality. The universal bound uses the Gaussian tail upper bound and the binomial weight census of the entire cube.

When c=o(λ), Gaussian Mills asymptotics also give
```
S ∼ 2^(j/2) · 4 exp(−3λ/8 − c²/(6λ)) / sqrt(6πλ).
```
Keep the factor exp(−c²/(6λ)) for growing j; dropping it is only justified if j=o(sqrt(λ)). Under λ≥4Q(log Q−O(1)) the exact single-overlap sum is nevertheless asymptotically the true overlap, even when this omitted factor tends to zero. This is a uniform result *inside the iterated Gaussian model*, not a simultaneous finite-residue-row approximation or a prime estimate.

The [open-leg tensor census](https://github.com/eliottcassidy2000/math/blob/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7/research/moonshine-general-open-leg-smith-via-chunk-transport.md) likewise keeps a named distribution of local configurations rather than just the total number. [Two-read branch comparisons](https://github.com/eliottcassidy2000/math/blob/3e462ccae1c6b613285598c7ad05564a9d14b85f/research/broadcast-two-read-common-contrast-exact-tv.md) keep the shared baseline while comparing alternative continuations. [Wired square and hexagon costs](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md) illustrate why simultaneous comparisons are sensitive to how seams overlap; here the scalar contribution is paid by the exact separation weight.
