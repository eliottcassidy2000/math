# The hidden XOR circuit has a Gaussian critical window, even with marked erasures

Extend the [sharp leading threshold](https://github.com/eliottcassidy2000/math/blob/e466062422afa88f3f8f8247968557f4314ed3e2/research/reconnection-hidden-binary-circuit-sharp-threshold.md) and the [fresh-packet noise budget](https://github.com/eliottcassidy2000/abstract-structures/blob/793e6dc0093f2c3edf91fbb1d73f295f084c6ecf/marked-matching-walk/hidden-circuit-sample-budget.md). The Fano-information argument used for the packet order does not give the transition profile. The bank's matching of exceptional pairs, combined with a likelihood tilt on each surviving support, does.

## Model and exact center

There are M distinct nonzero masks, all of the same size when using common coordinate retention. Under the hidden mask T each independent fresh packet has density 1+ρ χ_T against a fair binary word. The erasure pattern of a packet is independent of its word and is reported. Erasure patterns can have dependence between coordinates; they are iid across packets and every candidate support survives with the same probability s. If all coordinates are reported put s=1. Define
```
 κ = atanh(ρ),  j = (1/2) log(1−ρ²),
 I = j+κρ,
 μ = ms I,
 σ² = ms [(1−ρ²)κ² + (1−s) I²].
```
For a candidate U its entire log likelihood against the fair reference is L_U=j N_U+κ V_U, where N_U is its number of surviving packets and V_U is the sum of its parity signs on those packets. A partial support contributes a likelihood factor one, not a guessed sign.

Let M→∞, ms→∞, 0<ρ≤ρ₀<1, σ→∞, and (μ−log M)/σ→c∈ℝ. Then **the maximum-likelihood success probability converges to Φ(c), uniformly in the hidden mask** (and hence the same profile is optimal under the uniform prior). This allows s to vanish. For undisclosed uniform replacement the result applies instead with s=1 and effective bias d^rρ if each coordinate survives with probability d and supports have size r.

## Proof of the profile

Under T, each wrong candidate U has fair reported parity on the surviving packets, even after conditioning on the complete erasure patterns R. Its conditional exponential moment at parameter one is one, by the exact likelihood normalization. A union bound gives
```
 Pr_T(max wrong L_U ≥ log M+εσ | R) ≤ exp(−εσ).
```
Under T, L_T is a sum of iid terms, equal to zero on a non-survival and to j±κ with biased sign on a survival. Its mean and variance are μ and σ² as displayed. The bounded-summand Lindeberg condition holds, so (L_T−μ)/σ tends to normal. This includes weak bias, since σ→∞ and κ is bounded above.

For the lower bound, the exceptional dependence graph on wrong candidates is a matching: in any packet where U and V both survive, the two signs under T are independent unless U XOR V equals T. This statement holds conditional on the reported erasure patterns. An erasure pattern that punctures the true support simply makes the visible word uniform. All non-exceptional pairs of wrong scores are consequently independent conditional on R. No joint independence of all candidates is used.

Fix a large C. A candidate is typical for R if |N_U−ms|≤C√(ms). Regardless of how the candidates' survival events correlate within a packet, Chebyshev and Markov show that with probability at least 1−2/C² at least half the wrong candidates are typical. Choose an independent set of the exceptional matching inside that set, retaining at least (M−1)/4. For any such U apply its own likelihood tilt exp(L_U) to its conditional fair sign law. The surviving signs then have mean ρ. The tilted mean jN_U+κρN_U=N_U I differs from μ by at most C√(ms) I=O_C(σ); its tilted standard deviation is κ√(N_U(1−ρ²)), bounded above and below by constant multiples of σ for large ms. The usual uniform binomial CLT, since ρ≤ρ₀, gives a fixed positive lower bound δ(C,ε,c,ρ₀) on the tilted probability of
```
   log M−εσ ≤ L_U ≤ log M−εσ/2 .
```
Tilting back yields fair probability at least δ exp(εσ/2)/M. Therefore the expected number of wrong exceedances in the selected bank tends to infinity, and its variance is at most its mean by conditional pairwise independence. Conditional on the typical-set event, the lower threshold is exceeded with probability tending to one. Send C→∞ to remove the failure probability. Together, max wrong L_U=log M+o_P(σ), without any independence assumption between that maximum and L_T. Compare with the true normal fluctuation; lattice ties are squeezed by the same two εσ bounds and then ε→0.

## Why the quadratic threshold is not always the midpoint

Let n=ms and ρ→0. I=ρ²/2+ρ⁴/12+O(ρ⁶). In particular, imposing the *quadratic* calibration nρ²=2 log M does not guarantee 1/2 success. If (log M)/n^(2/3)→λ≥0 finite then c=(2λ)^(3/2)/12, and success tends to Φ((2λ)^(3/2)/12). Thus the leading constant two and the exact entropy center answer different questions. This is a fresh-packet law with marked erasures, not a claim about consecutive urn packets or prime labels. The [Gilbreath parity-sector example](https://github.com/eliottcassidy2000/math/blob/da48207a054bc9ea9148b85c75d5f1fd932d7166/research/ramanujan_gilbreath_full_wheel_antipodal_parity_blindness.md) similarly distinguishes detecting a known signed contrast from inferring it after pooling; its deterministic histogram witnesses supply none of the fresh-packet likelihood assumptions here.
