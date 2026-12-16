# A two-sided ballot filter for occupancy on a signed Collatz orbit

Let Tε(n)=n/2 for even n and (3n+ε)/2 for odd n, with ε=±1. Let S be any positive forward-invariant set on which Tε is injective. In particular S can be one nonrepeating forward orbit or one cycle. Write F(X) for the largest number of its heights in a translated interval of length X. Put α=log_3 2 and θ=H₂(α). Uniformly in S and the interval location, for X large,
```
F(X) ≪ X^θ (log log X)^2 / (log X)^(3/2).
```
This improves the [one-cutoff recursion](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md) by a logarithmic factor. The key is to charge contractions at *every* prefix, but never require a variable-time map to be injective. It does not prove descent.

## 1. Charge a separate cohort at each time

Let k=floor(log₂ X), and for a parity word let o_t be its odd count up to time t. Write S_t=o_t−αt. The length-t affine map has slope 3^(S_t) and absolute offset O((3/2)^t), by iterating the step bound |offset|≤1/2. Its parity word specifies one residue class modulo 2^t: for a fixed prefix, changing the input by 2^t changes its time-t value by the odd number 3^o_t, and thus toggles the next bit.

Fix d>0 large enough below. Classify inputs by the first checkpoint t at which
```
S_t ≤ -d - 2 log_3(t+1)    (1 ≤ t < k),
S_k ≤ -d                  (t = k).
```
Within a failing cohort, still group by the exact count o_t. For each fixed t and o_t the endpoints lie in a single translated interval of length at most X·3^(o_t−αt)+C X^γ, with γ=log₂(3/2)<1 (increase C for rounding). Injectivity is only used **within that fixed t**. Across different times the same endpoint may indeed be counted more than once; we bound by the sum of budgets, not by assuming the endpoints are globally distinct.

Set φ(X)=X^θ (log log X)^2/(log X)^(3/2) for sufficiently large X, extend by a positive bounded function below that range, and choose γ<η<1. Cohorts with linear length ≤X^η cost, inductively, at most O(k²) times the capacity at C'X^η, or o(φ(X)) times the induction constant. The remaining interval lengths are at most twice their linear length and have logs comparable to log X. Relative to φ(X) their total multiplicative induction cost is bounded by a constant depending on η times
```
3^(-d θ) [1 + Σ_(t≥1) (t+1)^(-2θ)] · Σ_(j≥0) 3^(-j θ).
```
Here j indexes how far the exact odd count is below the highest failing one at that time. This sum is finite because 2θ>1. Taking d large makes the total less than 1/2; the small cohorts can be made less than 1/4 for large X. Every queried interval is strictly shorter than X, so the induction closes as soon as the uncharged part is O(φ(X)).

## 2. The uncharged words pay two survival costs and one local cost

Under independent Bernoulli(α) increments for o_t, the centered walk S_t has mean zero, bounded steps in [−1,1], and fixed positive variance. Every uncharged word satisfies S_t≥−B for t≤k, with B=d+2 log_3(k+1), and S_k>−d.

For such centered walks the probability, starting from x≥0, to stay nonnegative for m steps is O((1+x)/sqrt(m)). Here is an elementary proof also valid for the negated increments. If x≥sqrt(m), use 1. Otherwise stop on exiting [0,R) with R=sqrt(m). The mean martingale bounds the probability of upper exit by (x+1)/R. The squared martingale then bounds the expected exit time by O(R(x+1)): the stopped square is at most 1 on a lower exit and (R+1)^2 on an upper exit. Stopping first at a bounded time gives finiteness of the exit time using the bounded stopped square, so passage to the exit time in the martingale identities is valid. Markov's inequality bounds the contribution of not exiting by time m.

Now fix an endpoint s=S_k>−d and split the word into three blocks each of length comparable to k. The first block must stay above −B, a probability O((B+1)/sqrt(k)). The last block, read backward starting at s, must also stay above −B; by the same argument for the negated increments this has probability O((B+s+1)/sqrt(k)). These are events on independent blocks once s is fixed as a target. Conditional on the two exterior blocks, the middle block must hit one prescribed count to make the endpoint s; its largest binomial atom is O(1/sqrt(k)) by Stirling. Thus
```
P_α(uncharged and S_k=s) ≪ (B+1)(B+s+1)/k^(3/2).
```
A word at that endpoint has inverse Bernoulli weight exactly 2^(θk)·ρ^s, where ρ=(1−α)/α<1. Summing the bound over the unit-spaced endpoints s>−d gives O(2^(θk)(log k)^2/k^(3/2)) words: both the exponential sum and its first moment are bounded in terms of d only. Each length-k word has at most three representatives in an interval of length X. This proves the claimed O(φ(X)) cost and completes the induction.

The proof separates a marked first crossing from its destination; it is the same caution as the [overlap ledger](https://github.com/eliottcassidy2000/math/blob/665219aac3738d671c15a2aa1cf183f930323b96/research/collatz-two-sided-table-exact-overlap.md), where an endpoint overlap need not survive a path.

## Consequence for escape

By the [signed table product](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md), along a fixed nonrepeating orbit the height and A_j=3^o_j/2^j are comparable up to seed-dependent constants. The number of times j≤N with A_j≤j^(1/θ)(log j)^b is at most F(CN^(1/θ)(log N)^b)=o(N) for every b<3/(2θ), upgrading 1/(2θ). The critical-power reciprocal sum Σ_j A_j^(−θ) now converges, *without* inserting a logarithmic weight, by summing over dyadic bands: the m-th band costs O((log m)^2/m^(3/2)). These statements constrain hypothetical escape; they do not rule out a positive orbit with growing multiplier.
