# The untrimmed Li–Shen parity target fails on average

The [marked parity reduction](./binary-goldbach-li-shen-marked-parity-gap.md) is exact, but its suggested small upper bound for D(N) is **false for the untrimmed weight**. This is not a failure of the paper's theorem. Small-factor semiprimes supply a log log X excess in the average signed sum. Any parity-sensitive use of this route must trim them or subtract their contribution with the same mark.

For the [Li–Shen weight](https://arxiv.org/html/2612.02559v2#S2.SS1), let w_N(m)=max(W_N(m),0) and D(N)=Σ_{p prime} (N−p) w_N(N−p) μ(N−p), with complements at least 2. As X→∞,
```
Σ_(X≤N≤3X/2, N even) D(N) ≫ X³ log log X / log² X.
```
Proof: choose p in [X/2,3X/4], an odd prime q≤X^(1/10), and a prime r in [X/(2q),3X/(4q)]. Put N=p+qr. All such primes are odd for large X, and X≤N≤3X/2. The complement qr is squarefree since r>q, and exactly one of its factors is below N^(3/10); its positive weight is 2. Thus its contribution to D is at least X. Different triples give distinct (N,p) slots since q is the smaller factor. The prime number theorem gives ≫X/log X choices of p and ≫X/(q log X) choices of r uniformly in this q range (the left endpoints all tend to infinity and the intervals have fixed ratio 3/2). Summing prime reciprocals gives ≫log log X. All other positive-weight semiprimes have the same positive sign, so none can reverse this lower bound.

The negative terms come only from prime complements. For all N in this interval, their contributions run over pairs of primes ≤3X/2, at most O(X²/log² X) pairs. Each has absolute weighted contribution O(X), so their total is O(X³/log² X), smaller by the growing log log X factor.

In particular some even N in each sufficiently large such interval has D(N)≫X² log log X/log² X. The uniform sufficient inequality in the earlier note fails, even without assuming any unproved distribution theorem. This also rules out a uniform O(N²/log² N) bound on the untrimmed signed sum. The sign statistic can still detect binary Goldbach through the exact test D<T, but bounding D by a small unconditional 1+2 lower bound does not work. The [rough Chen pool](./goldbach-rough-chen-factor-matching-and-window.md) avoids this *particular* log log mechanism by already enforcing a power-of-N lower cutoff on factors; it does not itself prove the needed signed estimate.
