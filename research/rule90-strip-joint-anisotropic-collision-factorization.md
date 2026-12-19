# Rule 90 strip: exact joint collision at unequal time and distance depths

A live-cell sample in the limiting [half-triangle measure](https://github.com/eliottcassidy2000/math/blob/e8c6efd438d35064170ffae810ace0f0543245d7/research/rule90-dyadic-strip-joint-sierpinski-measure.md) has two binary addresses: backward time τ (digit 1 iff the ternary digit A equals 1) and distance ξ (the base-two carry sum of A=0,1,2, conditioned to ξ<1). Keep the first m time bits and the first n distance bits. For r independent samples, let P_r(m,n) be the probability that **all** samples match on both specified prefixes. Then for r≥2,
```
P_r(m,n) = 3^(-(r−1) min(m,n)) ×
  ((1+2^r)/3^r)^(m−n)              if m≥n,
  [binom(r,h)] K_r^(n−m) e_0         if n≥m.
```
The factor before the cases multiplies the appropriate branch. Here K_r is the [distance-only carry matrix](https://github.com/eliottcassidy2000/math/blob/2f06d5e8e4c14fb88cdf4b38682184ba58325b52/research/rule90-strip-distance-marginal-carry-collision.md), with entries (binom(r−h,j−h)+binom(h,j))/3^r. In particular equal-depth joint matching has exact probability 3^(-(r−1)n), even though the two projections separately are not uniform and have different collision dimensions. This counts rectangular dyadic bins, not a stationary center sequence.

## The shared block resets the carry

Read from right to left. If the time bits match, every A has the same parity: A=1 for time bit one, A=0 or 2 for time bit zero. If the distance output bits also match, all incoming carries must then be equal, since that output is (A+carry) mod 2. Thus the shared-digit transfer J has zero rows at mixed carries h=1,…,r−1. On the all-equal carries its two-by-two block is
```
[[2,1],[1,2]] / 3^r.
```
With common incoming zero, the three different all-equal-successor choices are all A=0, all A=1, and all A=2, sending carries 0,0,1. The other row is reflected. There may be mixed outgoing carries when A is restricted to 0 or 2, but such a state dies if it sees another shared digit and cannot pass the final all-zero-carry condition. Hence only the displayed block contributes to any positive shared length.

If n>m, use K_r for the additional least significant distance digits. The resulting incoming carry vector stays symmetric under h↔r−h. Its entries at 0 and r are equal, so the all-equal block simply multiplies its eventual zero entry by (3/3^r)^m. If m>n, conditioning only on a shared time bit leaves the carries independent fair: all A=1 leaves every carry unchanged, and the event all A are even sends each carry independently to 0 or 1. The time-only match probability per digit is (1+2^r)/3^r. The entrance distribution and conditioning normalization are as in the distance-only proof. This gives both branches, including m or n zero.

For r=2 and n=m+1 the exact probability is (5/9)·3^(−m). The factorization is not a product of marginal laws: it is the simultaneous mark that kills the mixed carry.
