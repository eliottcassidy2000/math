# Quantifying the deadline seam: exact variation and a covariance contraction

The [deadline-rank result](https://github.com/eliottcassidy2000/math/blob/e51de015a4dee53681dd99b45fcea2d6aac8f5fa/research/gilbreath-expiry-cut-rank-and-structured-wall-covariance.md) counts all linearly distinct futures. Their statistical influence can be much smaller even while the rank is unchanged.

Fix a finite cut on a supplied cap-three parity tape. Write h for the hidden state, d for the truncated last-mark deadline, and b for the first future inner mark (N+1 if absent). At fixed h the base suffix weight is its Markov weight times the indicator that the suffix passes every check after its first mark. Normalize this to a probability ν_h whenever that total is positive; it is precisely the future law at deadline N+1. For a reachable deadline d, the safe future distribution μ_(h,d) is ν_h conditioned on b≤d. In particular, for d≤e with positive continuation, the supports are nested and
```
TV(μ_(h,d), μ_(h,e)) = 1 − ν_h(b≤d)/ν_h(b≤e).
```
The event b≤d attains this variation. No mixing or positivity of individual transitions is needed.

Let d_* be the earliest deadline of positive posterior mass at h, and d^* the latest. Set ρ_h=ν_h(b≤d_*)/ν_h(b≤d^*). Every conditional suffix law shares at least ρ_h times μ_(h,d_*), as a measure, by the same nesting. Thus the suffix channel has an exact common-noise decomposition: toss a coin independently of the prefix at fixed h, with probability ρ_h output the shared suffix law, otherwise use the deadline-dependent residual. In particular its conditional mutual information between prefix and suffix is at most (1−ρ_h) H(deadline | h,safe): reveal the independent coin, then use that on the residual branch even a fully read suffix cannot carry more than the deadline entropy. Average in h. The *unconditional* information across the cut is therefore at most H(h | safe) plus this average, by adjoining h to the future.

For bounded prefix and suffix observables F,G with respective ranges of widths Δ_F,Δ_G, the residual covariance at fixed h satisfies
```
|Cov(F,G | h,safe)| ≤ (1−ρ_h) Δ_F Δ_G / 4.
```
Indeed the range of the deadline-conditioned mean of G is at most its width times the largest pairwise variation, here 1−ρ_h. Prefix/future conditional independence at (h,d), followed by Cauchy–Schwarz and the range variance bound, yields the formula. The full covariance splits into the between-hidden-state term and the average of these residuals. These bounds complement rank: even with many distinct deadlines, the extra covariance can be small if the viable suffix usually marks before the earliest expiry. The relevant probability is under the suffix law already conditioned on later safety, not the raw next-mark hazard.

Sharpness of the fixed-h covariance coefficient requires only two deadlines: balance their posterior probabilities, let F be the earlier-deadline indicator and G the indicator b≤d_*. The covariance equals (1−ρ_h)/4. All quantities here concern the supplied synthetic mark law on the fixed parity tape, not the true prime-gap heights.
