# Erdős #935: the escaping-square law at width c√N

The [factorial-baseline and rare-square result](https://github.com/eliottcassidy2000/math/blob/54ff30efd6b7f1b541a217eb5084636ef10eea6e/research/erdos935-growing-width-factorial-skeleton-rare-square-escape.md) gives a marked limit for widths below the quarter-power range. At the much wider scale k/√N→c>0, the square escape has a different tail, which can also be proved unconditionally. The [local conversion](https://github.com/eliottcassidy2000/abstract-structures/blob/8739ac2bec5d8bf483d56575e5a56920de5cdd6a/abstract-concepts/erdos-367-935-exact-local-powerful-block-conversion.md) is what isolates the single-site observation when p>k. The exponent-two pointwise question remains separate.

Choose a uniform integer start n in [N,2N). A marked escape is a prime p>k with p² dividing n+j, 0≤j<k. Define the finite sum
```
F(c,t)=c ∑_{d≥1} [√(2/d)−max(tc, √(1/d))]_+,    t≥1.
```
The probability of an escape equals (F(c,1)+o(1))/log k. The probability of having at least two escapes is o(1/log k). For 0<c<√2, F(c,1)>0, and the conditional probability of a unique escape with p/k>t and j/k in [u,v) tends to
```
(v−u) F(c,t)/F(c,1).
```
Its valuation is exactly two for large N. The function F(c,t) tends to 1/t as c tends to zero with t fixed, so this law has the same dilute limit as the narrower result, though it does not itself fill the intervening width range.

## Counting individual witnesses

Write n+j=d p². Since p>k≈c√N and n+j<2N+k, there are only O_c(1) possible positive integers d. For fixed d, marks not within k of the endpoints have exactly k possible starts, with (v−u)k+O(1) in the specified index window. The boundary ranges in p have length O_c(1) by taking square roots, so deleting their contribution costs only O_c(k/N). The prime number theorem therefore gives expected count of marked witnesses
```
[(v−u) F(c,t)+o(1)]/log k
```
because p/√N lies between max(tc,√(1/d)) and √(2/d), and log k~log√N. If c≥√2 this gives an o(1/log k) upper bound without dividing by F(c,1). Also p³>3N for large N, so no higher valuation is possible.

## Bounding collisions without the large CRT error

Two different marks in one window have distinct primes: successive multiples of p² are separated by p²>k. For any fixed cofactors d,e, collision requires |d p²−e q²|<k. Hence |p−αq|≤A for α=√(e/d) and a constant A depending only on c,d,e. Both primes are of order √N.

For irrational α, fix a squarefree integer M formed from the primes up to an arbitrary bound. If p is large then p is coprime to M. For each q, the number of candidate integers p within A of αq and coprime to M is a bounded Riemann-integrable function of αq mod M. Its integral divided by M is 2A φ(M)/M: for each reduced residue, the translates of its interval of radius A contribute total measure 2A, counting overlap with multiplicity. By [Vinogradov's prime equidistribution, as treated by Vaughan](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-distribution-of-p-modulo-1/98751083E04CE57F16D94FCF4D3B94E2), αq/M is equidistributed mod 1 over prime q. Thus, taking first N→∞ with M fixed and then M along primorials, the number of prime pairs in the strip is o(√N/log N).

For rational α=h/l in lowest terms, lp−hq is an integer in a fixed finite range. The offset zero cannot occur for distinct large primes. For each nonzero offset B, sieve q by an arbitrary finite set of primes r not dividing hlB. Among the r−1 possible reduced classes for the prime q, the single class hq+B≡0 mod r must be omitted (otherwise p=r, impossible for large p). The prime number theorem in fixed arithmetic progressions and then a growing fixed sieve bound show again that there are o(√N/log N) pairs, since the finite products of (1−1/(r−1)) tend to zero.

Sum over the bounded cofactor pairs and multiply by k possible starts per pair. After division by N the second factorial moment is o(1/log k). This transfers the individual-witness computation to the stated escape probability and conditional mark law by Bonferroni, or by deleting outcomes with multiplicity at least two. Finally
```
F(c,t)=c ∫_{tc}^∞ # {d≥1 : 1≤d x²≤2} dx.
```
The integrand is x^(−2)+O(1) for 0<x≤√2 and zero beyond √2. Thus F(c,t)=1/t+O(c) for fixed t as c→0.

The new step is to count pairs of nearby integer multiples of prime squares through the bounded cofactors. Counting the k² start classes for each pair would not give the needed error at this width.