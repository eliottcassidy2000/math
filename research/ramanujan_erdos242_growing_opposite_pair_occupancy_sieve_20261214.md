# An opposite-factor occupancy sieve for a growing Erdős–Straus bank

**Unconditional; prescribed denominators only.** Put L=log log X and Y=exp(L/log L). The number of primes p≤X, p≡1 mod 4, failing every named first denominator (p+q)/4 for primes q≡3 mod 4 up to Y is
```
at most X exp( −(1/4+o(1)) L² log L ).
```
In fact the proof only uses q>L², and only tests whether the denominator contains **two prime factors in opposite residue classes** modulo q. No factor-count budget or safe-prime hypothesis is needed. This is a window of rows larger than the [stabilizer log-log bank](https://github.com/eliottcassidy2000/math/blob/main/research/erdos242_growing_stabilizer_bank_20261214.md), and is not a bound for the unrestricted conjecture. It is complementary to [adaptive forced-factor certificate bounds](https://github.com/eliottcassidy2000/abstract-structures/commit/f10a21427853a25a53ec58f4e984f24604a7099c).

## The residue-pair obstruction and the categorical model

Discard p≤√X, at negligible cost. For an input p in the remaining range, if prime factors a,b of x=(p+q)/4 satisfy a≡−b mod q, then a and b are opposite divisors of x. The standard [signed divisor criterion](https://github.com/eliottcassidy2000/math/commit/9d1faba6ab707169931cfb3619736803634d3efb) gives the row. Thus a full failure forbids simultaneous occupancy of any opposite pair of factor-residue classes, in every row.

Let k be the number of ports in (L²,Y], take J=ceil(100 k L), w=exp(exp(2L/log L)), and z=X^(1/(100J)). For auxiliary primes ℓ in (w,z], mark a hit (ℓ,q) if p≡−q mod ℓ. For p≡1 mod 4 a hit implies ℓ divides (p+q)/4. The mark carries the residue ℓ mod q. In bounding the number of missed primes we may count **all integers** obeying the necessary occupancy restrictions. Since ℓ>Y, the k hit classes at ℓ are distinct. The ideal model is independent across ℓ and categorical at ℓ: each q has probability 1/ℓ, and no mark has probability 1−k/ℓ. For any consistent specified set of marks, CRT gives the actual fraction of integers in [1,X] as its ideal probability plus O(1/X). Inconsistent sets (two different q at the same ℓ) have probability zero in both models.

## Truncation applies to the entire hit configuration

Let λ be the expected total number of marks in the categorical model; λ≤2kL for large X. For a specified hit set S of size at most J, use the even truncation at 2J of inclusion–exclusion on *all other marks*, after imposing S, to upper bound the probability that S is the whole hit set. Apply CRT to every term and reverse the truncation in the ideal model. The ideal truncation error for this S is bounded by
```
Pr_ideal(S is contained in the hit set) · λ^(2J+1)/(2J+1)! .
```
Indeed conditioning on S only removes those ℓ and leaves the other coordinates categorical. Sum over the S with the desired occupancy property. The sum of the displayed inclusion probabilities over every S of size at most J is at most exp(λ), so the total ideal error is exp(−Ω(kL)). The total CRT error is at most poly(J)·(2kz)^(3J+1)/X = X^(−0.97+o(1)); the factor 2 accounts for assigning a term's marks to either part of the inclusion–exclusion. Finally the probability of more than J actual marks is bounded by summing over all (J+1)-subsets of present marks, giving at most λ^(J+1)/(J+1)! plus (kz)^(J+1)/X. Consequently any prescribed property of the whole hit configuration has actual probability at most its categorical-model probability plus exp(−Ω(kL))+X^(−0.9), uniformly in the property. Both errors are negligible on the scale L² log L.

## Poissonization with a multiplicative rather than additive error

For each ℓ,q give an independent Poisson mark count of mean 1/(ℓ−k). At a given ℓ, condition the total on being at most one. The resulting probabilities are exactly 1/ℓ for each row and 1−k/ℓ for none. Across all ℓ this conditioning costs a factor exp(O(k²/w))=1+o(1) in any event upper bound, since for mean μ the probability of at most one is exp(−μ)(1+μ). This avoids using a total-variation Poisson error larger than the rare event being estimated.

Before conditioning the counts in distinct buckets (q,c mod q) are independent Poissons. By [Siegel–Walfisz](https://doi.org/10.1007/BF01218882) and partial summation, uniformly in the port and nonzero residue,
```
μ(q,c) = sum_(w<ℓ≤z, ℓ≡c mod q) 1/(ℓ−k)
       = (1+o(1)) L/(q−1).
```
Here q≤sqrt(log w), and log log z−log log w = L−O(L/log L). For instance the prime-counting error can be taken O(t/(log t)^4) from w onward; its summed reciprocal error is negligible uniformly relative to L/q. Replacing 1/(ℓ−k) by 1/ℓ costs O(k/w). All bucket means tend uniformly to zero because q>L².

For the disjoint unordered pairs {c,−c} in a port, the probability of no simultaneous positive counts is exactly the product of
```
1 − (1−exp(−μ(q,c)))(1−exp(−μ(q,−c))).
```
The negative logarithm of the product across pairs and ports is
```
(1+o(1)) (L²/2) sum_(L²<q≤Y, q≡3 mod 4) 1/(q−1)
= (1/4+o(1)) L² log L.
```
The last equality uses [Mertens in the fixed progression](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf): the harmonic prime sum is (1/2)log L+o(log L). This gives the asserted bound. The same proof works for the input-dependent cutoff exp(log log p / log log log p): for p>√X use the cutoff at √X for the whole sieve, which leaves the harmonic asymptotic unchanged.

## Dictionary and limit

The [exact far-wheel occupancy law](https://github.com/eliottcassidy2000/math/commit/fb7b9eb9e3119499bb378d93079ca203d03789d2) and [competitive auxiliary prime probes](https://github.com/eliottcassidy2000/math/commit/12598cc3d3e7e990d8c8b6a52a6956e38d3aa7fd) distinguish exclusive hits from independent bins. Here the bins become independent only **before** conditioning; the normalization makes the rare-event comparison safe. In contrast to worst-case count budget methods, sparse occupancy collisions keep saving on ports q much larger than L. This is an upper bound on failures of a particular growing bank, compatible with infinitely many very sparse failures; it does not solve [Erdős #242](https://www.erdosproblems.com/242).
