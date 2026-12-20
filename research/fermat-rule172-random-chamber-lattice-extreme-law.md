# The longest Rule 172 chamber has an exact lattice phase

Fix p in (0,1), write q=1−p, and take n independent Bernoulli(p) bits on a zero exterior. Let T_n be the first tick at which the row is fixed under Rule 172. Define
```
λ=(p+sqrt(p²+4pq))/2,   μ=(p−sqrt(p²+4pq))/2,
b=1/λ,   A=p q² (λ+p²q)/(λ−μ).
```
For integer t=log_b(n)+O(1),
```
P(T_n≤t) = exp(−A n λ^t) + o(1).
```
In particular, along any subsequence with fractional part of log_b(An) converging to θ, the centered clock T_n−floor(log_b(An)) has limiting CDF at each integer s equal to exp(−b^(θ−s)). The phase is genuine: there is not one universal rounded limit. Also T_n/log_b(n)→1 almost surely in a common prefix coupling.

For fair bits the base is 2/φ, not 2, and A=(φ+1/4)/(8 sqrt(5)). This is a finite random seed result for Rule 172, not a statement about Rule 30 or about the distribution of prime gaps. Compare [Fukś's exact deterministic forward formula](https://arxiv.org/html/2002.09362#S4) and the [finite-seed chamber clock](https://github.com/eliottcassidy2000/math/blob/ca73c160405aea526d26459d14002f0c8195a4ef/research/fermat-rule172-exact-chamber-stopping-time.md).

## The exact one-chamber tail

Start a chamber at its first 1. Its word ends immediately before the next run of two or more zeros, contains no internal 00, and begins and ends in 1. With the initial 1 conditioned on, let W_k be the sum of its word weights before reading the two trailing zeros. Reading from the left gives W_1=1, W_2=p and W_k=p W_(k−1)+pq W_(k−2): just after the first 1 one either reads a 1, or reads 01, and continues from that 1. Thus
```
W_k=(λ^k−μ^k)/(λ−μ),   P(length=k)=q² W_k.
```
The stopping time of one full chamber is length minus one, with an extra tick iff the penultimate entry is zero. For t≥1, all lengths through t finish by t. At t+1 only words ending in 11 finish by t, contributing q²pW_t. Because 1−p−pq=q², the recurrence gives
```
P(chamber time>t) = q² (sum_(k≥t+1) W_k − p W_t)
                  = W_(t+1) + p² q W_t.
```
This endpoint correction changes the intensity constant, not the exponent. In the fair case W_k=F_k/2^(k−1); the tail above is (4F_(t+1)+F_t)/2^(t+2).

## Boundary and random number of chambers

Couple all finite words as prefixes of one infinite Bernoulli tape to the right, padded by zeros on the left, and take full chambers in that infinite tape. Successive chamber words are iid: the next first 1 comes at a stopping time after the previous separating pair, and the fresh tail beyond it has the original Bernoulli law. Let C_n count chambers in the prefix whose trailing pair was already read. The number of started chambers differs by at most one; it counts the occurrences of 001 (with the two left exterior zeros included). Thus C_n/n→p q² almost surely and C_n=p q² n+O(n^(2/3)) with probability 1−O(n^(−1/3)); the indicators are independent at separation at least three, so their count has variance O(n). The clipped final chamber cannot take longer than its full version: its width only decreases and the correction is at most one.

Let M_k be the maximum of the first k full chamber times, with M_0=0. Then M_(C_n)≤T_n≤M_(C_n+1) pointwise, with no independence assumption between C_n and M_k. Sandwich by deterministic k=pq²n±O(n^(2/3)) and insert the exact tail into (1−P(chamber time>t))^k. This yields the claimed asymptotic uniformly in each bounded log window, since |μ|<λ<1. The almost sure assertion follows from the iid maximum law: on k=2^j the respective probabilities of exceeding (1+ε)log_b k and staying below (1−ε)log_b k are summable by the union bound and the same exact-tail formula. Monotonicity then fills the gaps. Fractional phase subsequences are attained by n nearest to b^(k+θ)/A (using a one-sided rounding at phase endpoints).

Check: direct enumeration of chambers through length 20 reproduces the Fibonacci weight counts at p=1/2, and the exact rational tail there agrees with the two-root expression at deadlines 1–17. The earlier 262,143-seed forward replay verifies the deterministic chamber timer, not the limiting probability claim.

This is an instance of independent chambers created by a proved permanent separator. The dual cap-six discussion has a cone-specific comparison but does not currently furnish such separators on the prime tape; neither the renewal count nor the random law can be imported there.
