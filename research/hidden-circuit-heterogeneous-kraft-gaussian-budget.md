# The heterogeneous Walsh bank has a Kraft-type decoding budget

Use the [rate-class group penalty](https://github.com/eliottcassidy2000/math/blob/316fe417a4d9d1a2d48eb1d58d6809bff0309df5/research/hidden-circuit-heterogeneous-survival-group-penalty.md) and the [marked sampling budget](https://github.com/eliottcassidy2000/abstract-structures/blob/793e6dc0093f2c3edf91fbb1d73f295f084c6ecf/marked-matching-walk/hidden-circuit-sample-budget.md). No uniform survival, fixed number of classes, or independence between wrong scores is needed.

The model has iid fresh packets and a finite bank of distinct nonzero binary Walsh masks U. Under alternative U, the un-erased packet has density 1+ρ_U χ_U relative to the fair law. Erasure flags are independent of the packet and have the same law under all hypotheses, but overlaps across masks are arbitrary. The log likelihood L_U against the fair null adds log(1+ρ_U χ_U) only on packets where U survives. For U≠V, each surviving χ_V is fair under U, conditioned on the flags, so E_U exp(L_V)=1 even when the candidate scores are correlated.

**Finite budget bracket.** For thresholds t_U define B=Σ_U exp(−t_U). A decoder can attain simultaneous success at least Pr_U(L_U≥t_U)−B for every U: report a unique threshold crossing (otherwise report failure or guess). Conversely every decoder, even randomized, satisfies
```
Σ_U exp(−t_U) [Pr_U(correct) − Pr_U(L_U ≥ t_U)]_+ ≤ 1.
```
For the direct bound, union bound the wrong crossings with Markov. For the converse, on correct outcomes below threshold the likelihood density is less than exp(t_U) times the null density. The null probabilities of different correct decisions sum to at most 1. This is why a complexity penalty is necessary for **simultaneous** performance, not merely a prior preference.

## Sharp unequal Gaussian window

Write μ_U, σ_U for the mean and standard deviation of L_U under U. Suppose the standardized laws converge to N(0,1) uniformly in the bank, σ_min→∞, and the unique solution x_* of
```
Σ_U exp(−μ_U + σ_U x_*) = 1
```
stays bounded along the sequence. Then the minimax correct probability is Φ(x_*)+o(1), even with a growing number of rate classes and without seeing the true class. Here uniformity of the Gaussian approximation holds, for example, when m min_U s_U→∞ and 0<ρ_U≤ρ₀<1: the summand's third centered absolute moment is O(s_U ρ_U³), while its variance is at least a constant times s_U ρ_U². This gives the uniform Berry–Esseen bound; σ_min→∞ is still required for the decoding theorem.

For the lower bound put t_U=μ_U−σ_U(x_*−ε); then B≤exp(−εσ_min) and true crossings approach Φ(x_*−ε). For the upper bound put t_U=μ_U−σ_U(x_*+ε); now B≥exp(εσ_min). A decoder with worst-case success exceeding Φ(x_*+ε) by a fixed positive margin would violate the finite converse. Let ε decrease after the asymptotic limit. The method also gives a heterogeneous target vector: if Σ exp(−μ_U+σ_U(x_U−ε))→0 for every ε>0, the simultaneous target Φ(x_U) is asymptotically achievable (uniform bounded x_U). If Σ exp(−μ_U+σ_U(x_U+ε))→∞ for some ε>0, that only rules out simultaneously *improving* each target by the corresponding ε-standard-deviation amount. In the other direction, divergence with x_U−ε rules out the targets themselves, by the finite converse.

For example, if all groups have σ_U=σ(1+o(1)) uniformly, μ_U−log M_g=σ(x+o(1)) uniformly, and log G/σ→τ, then x_*→x−τ. Even though each group is at its own Φ(x) window when revealed, the unknown group costs τ standard deviations; no decoder can remove it. When log G=o(σ), the penalty incurs no first-order shift. Arbitrary candidate-specific strengths and correlated flags enter only through the true-score mean and variance in this window. None of this applies to adjacent dependent blocks of one urn without checking the two finite inequalities.

### Conditioning on the observed flags

The budget bracket holds pointwise for the entire flag pattern: its distribution is common to every alternative, and wrong Walsh parities are still fair conditional on that pattern. Thus thresholds and their Lagrange multiplier may depend on the reported flags without losing the converse or paying an extra union bound over flag patterns. The conditional true-score mean and variance for U become n_U I_U and n_U(1−ρ_U²)atanh²(ρ_U), where n_U is its observed survivor count. This matches the distinction in the [common-flag Poisson mixture](https://github.com/eliottcassidy2000/math/blob/11fb8bfbd4e695d32235dbff9f0bb2be11894bca/research/reconnection-common-erasure-poisson-mixture.md) between conditioning on an observed clock and centering by its mean. Caution: averaging a conditional minimax value over flags supplies a lower bound on unconditional minimax, not automatically an upper bound. In the upper-bound argument the hardest alternative may vary with the flags, whereas the true alternative is fixed before they are drawn.
