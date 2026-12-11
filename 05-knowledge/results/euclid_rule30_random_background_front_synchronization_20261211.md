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

## Two-site lookahead improves the mean constant to 11/6

For the fair background the same full synchronization time has expectation at most (11/6)(m+1). There is also an exponentially small probability of exceeding (11/6+epsilon)m for each fixed epsilon>0.

Let u,v be the top two potentially unsynchronized bits, and a,b the next two common bits above u at the current time. Write a' for a one time step later. If a=1, take the same one-step reset of u. If a=0, after one step u'=u XOR b and v'=v OR u. If a'=1, the second step resets u, and when b=1 it also resets v: v''=(v OR u OR (u XOR 1)) XOR 1=0. If a'=0 claim no progress (even if the data permit some).

Keep two states: F means the next a is fresh, and Z means it is forced zero. When using a=0, the tested b and a' are fresh, in that order: their farthest initial indices are respectively one and two beyond the index for a. After progress by D sites over two updates, the next a's farthest index is four minus D beyond the old one, hence it is fresh except when D=2. Exactly in that exceptional case, the new adjacent column is the v'' just proved zero. After the one-step progress branch the next guard index advances by one, and neither b nor a' was tested. Thus the table is exact for the proposed sweep (not necessarily for the earliest possible synchronization):

|Current state|Probability|Steps T|Advance D|Next state|
|---|---:|---:|---:|---|
|F|1/2|1|1|F|
|F|1/4|2|0|F|
|F|1/8|2|1|F|
|F|1/8|2|2|Z|
|Z|1/2|2|0|F|
|Z|1/4|2|1|F|
|Z|1/4|2|2|Z|

Take h(F)=0 and h(Z)=5/6. Each row group gives zero conditional mean for T-(11/6)D+h(next)-h(current). Stop on advancing at least m sites. The number of rounds is integrable (each round advances with conditional probability at least 1/2), and the overshoot is at most one. Bounded-increment optional stopping gives the stated mean bound. For the deviation bound sum the martingale at a round just before t=(11/6+epsilon)m: if absorption has not occurred, its progress is less than m and its elapsed time at least t-2. Union-bound over at most t rounds using bounded-increment Azuma; this is O(exp(-c_epsilon m)) after adjusting the constant. One may pad below site zero when the last round attempts to advance twice; those extra sites cannot affect the observed bank.
