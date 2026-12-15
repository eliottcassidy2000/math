# Cap-three walls with correlated marks: exact Markov erasure threshold

The [independent-mark threshold](https://github.com/eliottcassidy2000/math/blob/a92c9a600d11d46ad13e3d27cebbcd29db43ac86/research/gilbreath-cap-three-infinite-erasure-threshold.md) extends to a binary Markov tape, even when adjacent marks are negatively correlated. Fix the protected prefix from the cap-three interval theorem. The remaining marks may follow a time-inhomogeneous two-state Markov chain whose four transition probabilities at every site are at least δ>0, with both initial probabilities at least δ. Let q_i be the exact probability that essential free interval I_i contains at most e marks. The probability of surviving every e-mark erasure is positive exactly when each interval has length >e and Σ q_i is finite. As before, do not include intervals already satisfied by a protected mark. The entirely zero prescribed wall has its separate forced-prefix rule.

## Convergence without positive association

Choose a finite cutoff K with Σ_{i>K}q_i<δ. Condition on an all-one free prefix covering the first K intervals. That event has positive probability and secures those intervals. Every later interval fully inside the prefix is also secured. For a crossing interval, fix any realizable prefix: its contribution to the number of marks is at most the contribution from the all-one prefix. Conditional laws for the suffix given two different prefix-end states have likelihood ratios at most δ⁻¹, by comparing just the first transition (the remaining transition factors are identical). Therefore the deficiency probability under the all-one prefix is at most δ⁻¹ times its probability given any other prefix. The same comparison works for an interval wholly in the future. Averaging gives the bound q_i/δ. The union bound on the remaining tests is strictly less than one.

## Divergence: one anchor and exponentially decaying influence

Let A_i require deficiency and a marked predecessor, deleting at most one interval if its predecessor is not free. Conditioning on that predecessor, probabilities of deficiency differ by at most a factor δ⁻¹ between the two states. Since the predecessor is marked with probability at least δ, P(A_i)≥δ²q_i. Overlapping extended supports obey exactly the earlier pointwise bound: at most e later occurring anchors can charge to one earlier occurring anchor, because each uses a distinct remaining mark in the deficient interval.

For disjoint extended supports, condition on the chain through the right end of the earlier support. At distance d≥1 from that end to the later predecessor, two possible terminal states yield future initial-state laws differing in total variation by at most (1−2δ)^d: a single step contracts the difference by at most 1−2δ. Hence the covariance of the two indicators is bounded above by P(A_i)(1−2δ)^d. For fixed i, those positive distances are distinct. The sum over disjoint later supports costs at most P(A_i)/(2δ). The variance of the total anchored count is therefore O_(e,δ)(its mean), making the probability of avoiding all failures zero when Σq_i diverges.

## Homogeneous closed form

For a fixed positive transition matrix let a=P(0→0). A length-k word with exactly m≤e ones has probability bounded above and below by positive constants times a^k, uniformly in k: replacing the all-zero word changes at most 2e transitions and at most the initial-state factor. There are binom(k,m) such words. Thus for k>e the Markov threshold is exactly
```
Σ_k ΔL_k · k^e · a^k < ∞.
```
This is a persistence threshold, not a marginal-density threshold. For example symmetric chains with a=1/4 and a=3/4 both have fair stationary marks. Choose increasingly spaced record starts k_j with increments ΔL_{k_j}=2^{k_j} (leave enough ones to place the next run). The threshold converges for the first chain and diverges for the second, at every fixed erasure budget, provided the first test is longer than that budget. In particular the fair-bit one-site histogram does not determine the answer even at e=0.

This builds on the standard [Markov-binomial occupation model](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/D5C20E07749F1CA8D39048349066A606/S0021900200008548a.pdf/div-class-title-on-multimodality-of-the-markov-binomial-distribution-div.pdf), but the interval overlap bound reads a named relation across the cut. It does not claim that prime gaps are Markov, eventually capped, or independent.
