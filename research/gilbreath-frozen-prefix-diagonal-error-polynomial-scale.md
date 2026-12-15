# Diagonal error accounting makes the frozen-prefix alias scale polynomial in prefix length

The [arbitrary-prime-prefix pulse construction](https://github.com/eliottcassidy2000/math/blob/1555c93367c7b0572e8f5f659a2dff5115c2d084/research/gilbreath_moment_alias_after_arbitrary_true_prime_prefix_20261215.md) retains a genuine prefix and a fixed wheel. The [truncated Pascal comparison](https://github.com/eliottcassidy2000/each-problem/blob/79ce91baff2a1ad0b107f61762eb3771364fc3fa/gilbreath/quantitative-frozen-prefix-cooling-and-late-edit-bound.md) is polynomial in the moment cutoff for fixed prefix width. A diagonal bound gives the complementary result: **the required edit and ramp scales are polynomial in the prefix width at fixed moment cutoff and wheel**.

Keep j genuine prime labels. Append an odd synthetic label r congruent to −1 modulo the odd wheel product W (the first such r is within 2W of the prefix), then use the baseline gap ramp a_i=C(i−j+1)+2·1[i=j] for i≥j. C is even and a multiple of W. Add δc, where c is the coefficient vector of x^(n−m)(x−1)^m and δ is a positive common multiple of 2, M and W. Take C>2δ max_i|c_i|+2 so signed first differences of the perturbed ramp are positive. The two tapes retain the genuine prefix, agree pointwise mod M, and match indexed gap moments through degree m−1. Both tails pass the fixed wheel: their bridge labels equal −1 and their ramp labels equal +1 there.

## Explicit cooling

At row two the baseline has rightmost nonzero entry 2 at column j, with zeros beyond it. Let H=max D²a. Once a length-k suffix on the right is in [0,2], its entries are even and, on dividing by two, follow Rule 90. On that suffix the operator over F₂ is I+S with S^k=0, so its period divides the first power of two ≥k, at most 2k. The nearest cell in the suffix cannot be zero for an entire period: if it were, its own recurrence would force the next cell to be forever zero, and so on, contradicting the persistent 2. The uncooled cell, while above 2, therefore subtracts 2 at least once per period. Summing over the j uncooled cells gives a uniform cooling deadline of 2+ceil(H/2)·j(j+1). Parity then makes the baseline apex exactly 1.

## Diagonals and the signed second-difference proxy

Initialize the integer proxy at row two by u_(2,i)=|Δ²c_i|, taking the **ordinary signed second difference before the absolute value**. In general this need not equal D²c. The positive signed first differences of the actual ramp give exact equality between D²(a+δc) and δu beyond column j; at j the +2 pulse makes an error of at most 2. On evolving u by ordinary absolute differences, the right columns remain exact and the error at j stays at most 2.

Let E(i,d) be the absolute discrepancy at column i and time t=n−m−i+d. On the diagonal d=−1 the edit has not reached that cell; the proxy is zero and the actual value has cooled to ≤2, provided n is large enough for the whole diagonal to be after cooling. The boundary column j is bounded by 2 throughout. The two discrepancy parents give
```
E(i,d) ≤ E(i,d−1)+E(i+1,d).
```
Hence E(i,d)≤2·binom(j−i+d+1,d+1) by Pascal recursion. At the apex d=m, so it suffices to choose **δ>2·binom(j+m+1,m+1)+1**. For fixed m the required scale is O(j^(m+1)) up to the fixed divisibility. Mod 2 the signed second-difference proxy equals the second Pascal row of c; its dyadic apex reads c₀+c_n=1. Thus the actual modified apex is odd and greater than 1.

For example keep all primes through 19, append r=209, use W=105, M=8, m=2, δ=840 and C=3570. The diagonal error bound is 330, versus 2048 from the full horizontal doubling bound. Direct integer folding gives apices (1,831) at depths 2048, 4096 and 8192. The observed cooling can of course be earlier than the general deadline. The bridge and ramp still skip primes; this is not a consecutive-prime construction or a Cramér-scale prime gap bound.
