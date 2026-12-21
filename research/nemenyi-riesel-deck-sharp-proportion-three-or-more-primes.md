# With three or more odd primes, a single shortest stride is the sharp extremizer

Extend the [sharp primitive-lift proportions](https://github.com/eliottcassidy2000/math/blob/2ef568fe58772f6b0f2afc50bb2ad68faf68cffe/research/euler-riesel-sharp-primitive-lift-proportions.md) of the finite deck-character gluing quotient. Fix the support S of prime divisors of an odd clock, with |S|≥3, and let p₀=min S. Among all clocks on this support, seams, and compatible strides, the smallest exact-period fraction within a stride-fixed fiber is
```
1 − (prod_(p∈S, p≠p₀) p)^(-2(p₀−1)).
```
It is attained at the squarefree clock prod S and stride k=p₀ for every seam. For three odd primes the universal sharp fraction is **1−35^(-4)**, attained at clock 105 and stride 3. The full-clock stride is not the worst one.

## Squarefree comparison conditional on the stride

Use the [independent divisor marks](https://github.com/eliottcassidy2000/math/blob/0ecf3b7bc77e7e3a4d21951f77957bc6171351d6/research/lagrange-riesel-deck-period-independent-divisor-marks.md). Conditioning on period dividing a compatible k just omits the marks whose divisors do not divide k; all other marks stay independent. Its required seam minimum can only help reach the exact stride. Let A be the primes dividing k and b_q=v_q(k)>0 for q∈A. Compare to the squarefree clock on S, conditioned on the squarefree stride prod A.

For each nonempty subset T⊆A, the squarefree model has a mark at u_T=prod T. Each source prime p∈S outside T contributes weight φ(u_T), and those in T contribute zero. In the actual clock use the distinct marks at u'_T=prod_(q∈T)q^b_q, all dividing k. If p is outside T, u'_T divides the prime-to-p part of the clock, so every p-layer contributes φ(u'_T)≥φ(u_T). The subtraction in the source weight is zero because T is nonempty and excludes p. Other contributions are nonnegative. Thus the occurrence probability of the actual mark is at least that of the corresponding squarefree mark. Couple independently for all T and forget the extra marks: any subset of top rungs covered in the squarefree model is covered in the actual one. This proves that the squarefree exact-period fraction at stride prod A is a lower bound, not just a marginal comparison.

## The worst squarefree stride uses only p₀

Write D=prod S. At a singleton stride q, failure has probability B(q)=(D/q)^(-2(q−1)). The exponent (q−1)log(D/q) increases for q between the smallest and largest primes: its derivative log(D/q)−1+1/q is positive since D/q is at least the product of the smallest two primes. Hence the largest singleton failure probability is B(p₀).

If |A|≥2, consider losing any top prime q∈A. Relative to the singleton case the loss exponent in each other source does not decrease. Pick a second active prime a∈A and a source prime p outside {q,a} (possible because |S|≥3). Its gcd weight now includes the additional factor a, so this source alone gives extra suppression p^(-2(q−1)(a−1))≤4^(-(q−1)). Therefore the union of all top failures has probability at most
```
B(p₀) Σ_(q∈A) 4^(-(q−1)) < B(p₀),
```
even if the sum includes all integers q≥2. The empty stride has no failures. This proves the claimed extremizer, and taking the smallest possible primes gives the 105 example. For any prescribed number t≥3 of distinct odd primes, the sharp universal bound similarly uses the first t odd primes and stride 3. This concerns abstract finite lifts, not the graph embedding or an arithmetic Riesel covering.
