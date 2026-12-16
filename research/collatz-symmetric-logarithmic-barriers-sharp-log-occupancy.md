# Symmetric first-crossing checkpoints remove both log-log factors

For either shortcut Collatz map Tε(n)=n/2 if n is even and (3n+ε)/2 otherwise, let S be any forward-invariant positive set on which Tε is injective. Put α=log_3 2 and θ=H₂(α)=0.949955527…. Uniformly in S, the sign, and the location of a length-X interval I,
```
#(S ∩ I) = O(X^θ / (log X)^(3/2)).
```
The [two-sided first-crossing bound](https://github.com/eliottcassidy2000/math/blob/6b095eec591b2c751c786e2664c1f5c84379193f/research/collatz-two-sided-ballot-occupancy-refinement.md) had an extra (log log X)². The change is to mirror the checkpoint depth about the midpoint and retain the actual logarithmic barriers, rather than replace both by their worst depth.

## A moving logarithmic barrier costs only the ordinary survival factor

Take independent centered bounded increments of fixed positive variance σ², with absolute bound b. For X_j=x+W_j, x≥0, and fixed nondecreasing g(j)=c log(j+1), we claim
```
P(X_j ≥ -g(j) for 1≤j≤n) ≤ C(1+x)/sqrt(n).
```
The constant is uniform in x and n, with increment law and c fixed. First, survival above any fixed lower wall, with initial clearance h, is O((1+h)/sqrt(n)). To see this, stop the shifted walk on exiting [0,H), with H=√n, and assume h<H since otherwise the estimate is trivial. The mean martingale yields upper-exit probability at most (h+b)/H. The quadratic (y+b)(H+b−y) has drift −σ² before exit and is nonnegative through exit; stopping at a bounded time and then taking limits gives expected exit time at most (h+b)(H+b)/σ². The union of upper exit and late exit covers survival and proves the bound, with the constant adjusted for small n.

For the moving wall, denote the lower exit time by τ. The preceding estimate, using the fixed wall at depth −g(j), gives P(τ>j)≤C(1+x+g(j))/sqrt(j). Stop now at N, the minimum of τ, n and the upper exit at H=√n; again assume x<H. For p=1,2, discrete summation by parts gives
```
E[g(N)^p] = Σ_(j=1)^n (g(j)^p−g(j−1)^p) P(N≥j)
          ≤ C_p(1+x).
```
Indeed the summands for j≥2 are bounded by a constant times (1+x)(1+log j)^p / j^(3/2), using N≥j only if τ≥j. At the stopped time the negative part is at most g(N)+b, including at lower exit, and the positive part is at most H+b. The bounded-stopping mean identity gives E[X_N^+] = x+E[X_N^-]=O(1+x). Therefore the probability of upper exit by N is O((1+x)/H), and E[X_N²]≤(H+b)E[X_N^+]+E[(g(N)+b)²]=O((H+1)(1+x)). The square martingale identity E[X_N²]=x²+σ²E[N] bounds P(N=n) by E[N]/n=O((1+x)/√n). Surviving to n implies upper exit by N or N=n. This proves the moving-wall estimate, also for negated increments.

## Symmetric charging and exact likelihood

Take k=floor(log_2 X) and S_t=o_t−αt for the parity prefix. For t=1,…,k, charge a crossing of
```
S_t ≤ −d − 2 log_3(1+min(t,k−t)).
```
The endpoint threshold remains −d. In the proof of the [prior induction](https://github.com/eliottcassidy2000/math/blob/6b095eec591b2c751c786e2664c1f5c84379193f/research/collatz-two-sided-ballot-occupancy-refinement.md), replace (t+1)^(−2θ) by (1+min(t,k−t))^(−2θ). Its sum is bounded by twice the same convergent infinite series. More explicitly: within a fixed crossing time and exact odd count, slope 3^S_t sends the original interval to one interval of length at most X·3^S_t+O(X^γ), γ=log_2(3/2)<1. Use injectivity only within that time. Choose γ<η<1. Linear lengths ≤X^η cost at most O(k²) smaller intervals of size O(X^η); their inductive cost is o(X^θ/(log X)^(3/2)). For other lengths the carry is smaller than the linear length, logarithms are comparable to log X, and the inductive coefficient is bounded by a fixed multiple of
```
3^(−dθ) · 2 Σ_(j≥0)(1+j)^(−2θ) · Σ_(i≥0)3^(−iθ).
```
Choose d making this coefficient less than 1/2. Here i counts how far the exact odd count lies below the checkpoint cutoff. Every charged interval is smaller than X for large X.

Under Bernoulli(α), split an uncharged length-k word into thirds. Its first block must survive above the logarithmic wall with initial clearance d. For target S_k=s>−d, the reversed, sign-negated final block must survive above the same logarithmic wall with clearance d+s. Each has probability O_d(k^(−1/2)) and O((1+d+s)k^(−1/2)), respectively. Conditional on their increments, the middle block must hit a prescribed binomial count and costs O(k^(−1/2)). The two exterior block restrictions are independent for each prescribed target s.

To count words multiply the result by inverse likelihood 2^(θk)((1−α)/α)^s and sum over unit-spaced s>−d. This geometric sum with linear weight is bounded in k. Hence O_d(2^(θk)/k^(3/2)) uncharged words remain, each representing at most two starting heights in the original interval. Together with the charging bound this closes the induction for X^θ/(log X)^(3/2).

The earlier [table address distinction](https://github.com/eliottcassidy2000/math/blob/c6c07a2f47c4d30c73248c000913a622543ff721/research/collatz-two-table-rails-coprime-arrow-seams.md) matters here: the filters are on the named parity prefixes, not on an unmarked overlap of multiplication tables. The new gain is exactly the removal of the squared log-log factor. It is an occupancy bound for one orbit or an injective invariant set, not a proof of descent.
