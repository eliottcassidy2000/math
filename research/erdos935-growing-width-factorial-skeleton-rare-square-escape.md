# Erdős #935: factorial skeleton and the rare large-square escape

The [exact local conversion between #367 and #935](https://github.com/eliottcassidy2000/abstract-structures/blob/8739ac2bec5d8bf483d56575e5a56920de5cdd6a/abstract-concepts/erdos-367-935-exact-local-powerful-block-conversion.md) separates primes which can span several sites from primes which belong to one site. The [new pointwise part-(iii) deduction](https://github.com/eliottcassidy2000/math/blob/899f5e91b825f34085c522bbd1dfd46ad01efc82/research/erdos935-part-iii-from-powerful-progressions-preprint.md) uses an announced height theorem. Here is a separate, unconditional statement for typical starts, with growing k and an exact rare-event law. It proves neither the pointwise fixed-width limit nor the exponent-two upper bound.

Put M=∏_{0≤j<k}(n+j), Q=∏_{p^a||M, a≥2}p^a. Choose n uniformly among the N integers in [N,2N), and suppose 2≤k≤N.

1. **Factorial baseline.** Uniformly in k, E|log Q−log(k!)|=O(k). In particular, for any T tending to infinity, all but an O(1/T) fraction of starts have log Q=log(k!)+O(kT).
2. **Escape bound.** The probability that Q has any prime factor p>k is O(1/log k).
3. **Sharp escape and marked law.** If k→∞ and k≤N^(1/4−ε) for fixed ε>0, the escape probability is asymptotic to 1/log k. Conditionally on escape, with probability 1−o(1) there is exactly one prime p>k in Q, it occurs to exponent 2, and its unique site j satisfies the joint tail limit
```
Pr(p/k > t, j/k in [a,b) | escape) → (b−a)/t
    (t≥1, 0≤a≤b≤1).
```
The conditional formula can define the event using only the outcomes with unique p and unique j. Thus the marked index and the scaled prime separate in the rare-event limit, even though position and divisibility are not being modeled as independent at finite height.

## Proof

For each p^e the block count is at least floor(k/p^e); hence k! divides M, and Q(k!) divides Q. The primes in k! that are thrown out by Q(k!) exceed k/2, since below that threshold the count of multiples alone is ≥2. Their logarithms sum to O(k) by Chebyshev. Thus the negative part of log Q−log(k!) is O(k) deterministically.

For the positive part, the contribution of primes ≤k is bounded above by the total valuations at those primes, without the requirement of valuation at least two. For each site, averaging v_p over N successive integers gives at most 1/(p−1)+O(log(3N)/(N log p)), by counting multiples of p^e up to 3N. The weighted error over p≤k is O(kπ(k)log(3N)/N)=O(k). The difference between k/(p−1) and the factorial valuation is O(log k/log p+1) by the floor sum, including its geometric tail. Multiplying by log p and summing gives another O(k).

For p>k at most one site is divisible by p. For an individual site and p≤√(3N), the contribution with valuation at least two is counted by twice the p² indicator plus one indicator for each power p^e, e≥3. Its mean after weighting by log p is O(log p/p²+log(3N)/N). Summation gives O(1) per site. This proves the first assertion without a height theorem.

For the other claims let E_p be incidence of a multiple of p² in the block, p>k. There are exactly k start classes modulo p², so Pr(E_p)=k/p²+O(k/N). No p>√(3N) occurs. The sum of k/p² over p>k is asymptotic to 1/log k by the prime number theorem and partial summation. If k≤√(3N), the sum of errors is O(k/(√N log N)), and is O(1/log k); for larger k the escape event is empty. This proves the uniform upper bound.

Now restrict k≤N^(1/4−ε). For any fixed A>1, use only primes k<p≤Ak. The sum of first moments is (1−1/A+o(1))/log k. For distinct primes p,q in this range, CRT gives exactly k² joint classes modulo p²q², so their pairwise intersection probabilities sum to
```
O_A(1/log² k + k⁴/(N log² k)) = o(1/log k).
```
Bonferroni now gives the lower bound with 1−1/A, and letting A grow yields the asymptotic. The same pairwise estimate and the upper bound for primes above Ak, namely O(1/(A log k))+o(1/log k), show that multiple primes are negligible relative to escape. Summing the analogous p³ upper bounds gives O(k∑_{p>k}p^(−3)+kπ((3N)^(1/3))/N)=o(1/log k), so the escaping valuation is 2 with conditional probability tending to one.

Finally prescribe ak≤j<bk and tk<p≤Ak. Replace the k available classes by (b−a)k+O(1), count them in each p² wheel, and use the same second-order bound. This gives scaled first moment (b−a)(1/t−1/A) on multiplication by log k. The contribution of p>Ak and of nonunique escapes can be taken to zero by A→∞. Division by the escape probability proves the claimed joint law.

The surviving obstacle is pointwise: none of these averages excludes the thin starts where an unusually large square does occur. The quarter-power width comes from the CRT pair-count error and is not claimed sharp.