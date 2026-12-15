# Groups of consecutive prime gaps on one rail: a sharper sieve exponent

The [weighted one-gap sieve](https://github.com/eliottcassidy2000/math/blob/687583e9d29123944b809a9cd72393f8a684122b/research/heraclitus_gilbreath_weighted_gap_rail_banks_and_marginal_barrier_20261215.md) prices individual gaps. Now require k consecutive gaps to lie on the *same* rail 2+2Ht. Even when each individual gap can use a different quotient t, the shared prime endpoints give a stronger asymptotic bound.

**Result.** Fix k≥1, let ℓ=log X and Y=2X^(21/40). Among k-gap windows of consecutive primes wholly inside [X,X+Y], the fraction entirely on the rail is
```
O_k(H^(−k/(k+1)) + (log(2+log log X))^C_k / (log X)^k)
```
for an absolute-to-k exponent C_k, uniformly in H≥1 and sufficiently large X. In particular two consecutive on-rail gaps pay H^(−2/3), not H^(−1/2), apart from the log-scale remainder. It does not identify a Gilbreath failure or give a numerical verification bound.

## The shared-endpoint singular factors

For a real cutoff D≥2 put K=floor((D−2)/(2H)). For a short k-gap run with quotient vector (t₁,…,t_k)∈[0,K]^k, the k+1 primes have offsets given by the successive sums of d_i=2+2Ht_i. Every pairwise offset difference is
```
Δ_ij = 2(j−i + H(t_(i+1)+…+t_j)),   0≤i<j≤k.
```
At a prime exceeding 2(k+1), a collision among the offsets requires p to divide at least one Δ_ij. If there is no collision, the normalized local sieve factor is 1+O_k(p^−2). If a collision occurs, that factor is at most 1+O_k(1/p). Small primes contribute a bounded factor depending only on k. Hence the singular factor is bounded by O_k(∏_{i<j} b(Δ_ij)), where b(n)=∏_{p|n}(1+c_k/p) for a suitable positive c_k.

Write m=binom(k+1,2). By Hölder on the quotient box, it suffices to bound each average of b(Δ_ij)^m. Fix all the quotient coordinates except one in the interval (i,j]. Its difference traverses a linear progression with step 2H. Primes common to H and j−i contribute a bounded k-dependent factor; any other prime dividing H makes no contribution, except the fixed factor at two which is also bounded. Expand the remaining product over squarefree divisors, with local coefficient (1+c_k/p)^m−1=O_k(1/p). Every divisor class has at most (K+1)/d+1 representatives; the part with 1/d sums absolutely. The error product runs only over primes dividing the product P of the realized differences. Splitting at max(3,log(2P)) and applying Mertens gives O_k((log(2+log(2P)))^C). Since P≤(kD)^(K+1), this is O_k(K+1+(log(2+log(2D)))^C), with a possibly larger fixed C. This proves the weighted sum over all quotient vectors is at most O_k((K+1+(log(2+log(2D)))^C)^k).

## The length budget and optimum cutoff

Apply the [Selberg upper-bound sieve](https://www.numdam.org/item/JTNB_2006__18_1_147_0/) to the k+1 distinct shifts. For each fixed k, the interval estimate is O_k(Y/ℓ^(k+1)) times their singular factor for offsets ≤kℓ^(k+1). Here the uniformity is the standard translation case: for squarefree sieve moduli the residue count in the translated interval is Yν(d)/d+O(ν(d)), ν(d)≤(k+1)^ω(d), and a sieve level that is a sufficiently small fixed power of Y controls that error. The collision factors above are exactly those used in the sieve denominator. A zero local factor rules out the entire packet because all its proposed primes exceed the local prime.

Any gap longer than D can belong to at most k sliding windows, and the total length is at most Y. [Baker–Harman–Pintz, p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31) supplies ≫Y/ℓ actual primes, and subtracting k leaves the same order for the number of windows. Thus the retained fraction is at most
```
O_k(ℓ/D + (D/(Hℓ))^k + ((log(2+log(2D)))^C/ℓ)^k).
```
Choose D=min(ℓ^(k+1), ℓ H^(k/(k+1))). If capped, both of the first two terms are O(ℓ^−k). Otherwise they are both H^(−k/(k+1)). This proves the stated bound.

## An admissible symbolic tape hits the exponent for these marginals

If an odd prime p≤k+1 divides H, every rail shift is 2 mod p. Then any length-k run hits every class among its prime labels, which is impossible for actual primes in the large window. In the other case set B to the product of the odd primes ≤k+1, and restrict the quotient alphabet to t=t₀+Bs, 1≤s≤K₀=floor(c_k ℓ/H^(1/(k+1))), with t₀ chosen by 1+Ht₀≡0 mod B. All offsets in every word are then equal mod every small prime (including two), and a word of length at most k has too few offsets to fill any other prime's classes. In particular all short words are sieve-admissible, and their singular factors are uniformly bounded below in terms of k: the no-collision factors minimize the product at large primes and their deviation from one is summable.

Suppose K₀≥2. A cyclic de Bruijn tape of order k exists by the Euler tour on (k−1)-words, with one edge per k-word. Repeat the tape floor(c'_k Y/ℓ^(k+1)) times and cut it open. Each sliding k-word appears at most that many times. Each j-word with j≤k appears at most that many times K₀^(k−j), within the corresponding sieve marginal ceilings since K₀≤ℓ and the singular factors have a uniform lower bound. The total length is O_k(c'_k Y H K₀^(k+1)/ℓ^(k+1))≤Y for small constants. The number of windows is ≍_k Y/(ℓ H^(k/(k+1))). Thus the exponent is sharp in the count/length/overlap model even with exact word overlap and every individual word admissible. The construction does not produce actual consecutive primes, or one starting coordinate making the entire repeated tape admissible. Those are strictly stronger constraints.
