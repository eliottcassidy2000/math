# The next exact Mersenne partition band for primitive returns

In the synthetic subtract-one/double automaton, use the [primitive-return deficit dictionary](./riemann-gilbreath-prefix-primitive-return-mersenne-partitions.md). For k≥4 doublings set B=2^(k−1)−1 and d_*=2^(k−2)−2. Write P(d) for the number of ordinary partitions of d into positive Mersenne numbers. The number of primitive returns at deficit B+d, for 0≤d<d_*, is exactly

    P(B+d) − P(d) − Σ_(e=0)^d P(e).

At d=d_* subtract two more, except for k=4 when subtract only one more. Thus the first two lost partitions at d=0 extend to two different growing families. This is a boundary count for one primitive return, not a Collatz or Gilbreath prime-input assertion.

**Proof.** Let z_j count the subtractions before doubling j+1, so its deficit weight is 2^(k−j)−1. A premature return by the end of run i requires loss Σ_(j≤i) 2^(i−j)z_j≥2^i−1. The least deficit achieving it is (2^i−1)(2^(k−i)−1), attained only by taking z_i=2^i−1 and every other register zero. The minimum is B at i=1,k−1. Among all other indices its minimum is 3(2^(k−2)−1)=B+d_*, at i=2,k−2; these coincide when k=4.

The i=1 exclusion simply says the largest part B occurs, giving P(d) failures. For i=k−1 write A for the total number of parts. The final loss before that doubling is (B+d+A)/2, so failure is equivalent to A≥B−d. Each non-unit part 2^a−1 contributes 2·(2^(a−1)−1) to the excess of deficit over part count. Thus choose any partition into smaller Mersenne parts of e≤d, raise each exponent by one, and fill the remainder with ones. If the raised multiset has j parts its weight is 2e+j≤3d≤B+d, so filling is always possible. This is a bijective count of ΣP(e); the bound on d ensures none of those smaller parts needs an unavailable exponent. The two failure families are disjoint: a largest part spends B and contributes only 2^(k−2) to the final loss, and the remaining d can add at most d. This still falls below B at d_*.

At d_* the new interior-index minimizers are the single-register partitions just described. Neither contains the largest part. Their final losses are respectively 3·2^(k−3) and 2^(k−1)−2, both less than B, so neither was already excluded. This gives the endpoint correction. Direct replay of the linked height-constrained recurrence checked all 119 values in these bands for k=4,…,8.
