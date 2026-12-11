# Typical Rule 30 backgrounds synchronize the entire fastest-reader bank

Put m consecutive variable source bits at coordinates 0,...,m-1 and hold the higher coordinates fixed to a random background. In the frame moving two sites per step, we are reading those same m coordinates under
```
G(x)[j] = (x[j] OR x[j+1]) XOR x[j+2].
```
The comparison is among all 2^m choices of source under one common background, not among independent backgrounds.

For a background of independent fair bits, at time t the probability that at least two different reader responses remain is at most
```
Pr(Binomial(t,1/2) < m).
```
In particular the first time when the bank has one response has expectation at most 2m, and it is at most (2+epsilon)m with exponentially high probability for every fixed epsilon>0. Almost surely the bank eventually retains no source information at any fixed width. Yet a fixed zero background retains a superlinear number of stable responses as width grows (separate note `euclid_rule30_zero_background_front_rank_bound_20261211.md`), and special backgrounds can win short-horizon worst-case comparisons. There is no conflict: the quantifiers are different.

**Reset sweep.** Start at j=m-1. At time t all sites above j already agree across all sources. If their common site j+1 is one, the OR resets site j at the next update (its new value depends only on site j+2), so decrement j. If site j+1 is zero, do not claim a new reset. The already synchronized higher sites remain synchronized in both cases. Testing any reference source, such as the all-zero source, reads the common guard.

**Fresh bits.** For any i and t, G^t(x)[i] is the XOR of x[i+2t] and a function of smaller initial indices: the rightmost dependency is reached by exactly one fastest path, and its local slice is XOR. The guard tested at (t,j) therefore uses the fresh index j+1+2t. In moving to the next guard, t increases by one and j stays put or decreases by one, so the fresh indices strictly increase. Initially the first guard uses background site m. The index of every subsequent guard is decided before its fresh bit is read. Thus, conditional on all earlier exposed bits, the next guard is exactly fair. The sweep finishes at its m-th successful trial. The actual bank can synchronize earlier, which accounts for the inequality.

For independent biased bits with parameter p in (0,1), replace 1/2 by eta=min(p,1-p) for the same upper bound. For a binary Markov background with all transitions positive, take eta to be the minimum transition probability: expose intervening bits up to, but not including, the fresh index. Its conditional probability to take the required value is at least eta. In both cases the number of successful resets stochastically dominates Bernoulli(eta) trials up to absorption.
