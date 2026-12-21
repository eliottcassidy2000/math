# Sharp primitive-lift proportions for every integral clock

Use the finite marked deck-lift model and fixed fiber counts of [the no-gaps proof](./hadamard-riesel-no-gaps-in-marked-deck-lift-periods.md) and [even extension](./hadamard-riesel-even-deck-lift-period-exception-four.md). For any stride k with nonempty fixed fiber, consider the fraction of that fiber having *exact* period k. The sharp uniform lower bounds are:

| Clock family | Fraction | Equality |
| --- | --- | --- |
| Mixed odd | (1−5^(−4))(1−3^(−8)) | d=k=15 |
| Mixed with an even prime factor | 5/6 | d=k=6 |
| Odd prime power | 8/9 | d=9, k=3, order of seam at most 3 |
| Power of two | 3/4 | d=8, k=2 or 4, with the shorter fiber nonempty |

The last line excludes the known d=4, k=2 cases with seam order at most 2, where the fraction is zero. Mixed-clock equality is independent of the seam.

**Proof.** Let B_q be the event that a uniform stride-k-fixed lift is fixed by k/q, for q|k prime. Read all probabilities below in the same fixed fiber. In a mixed clock, for each source prime p≠q the drop of the prime-to-p cycle multiplicity is at least q−1; the remaining coefficient is at least one. Thus the marked fixed-count formula gives
```
Pr(B_q) ≤ product_(p|d, p≠q) p^(−2(q−1)).
```
All other terms are monotone in the stride, including the p=q term: on admissible strides its loss when the capped p-valuation drops from b to b−1 is a nonnegative number, obtained by doubling [c(a−b)(p^b−p^(b−1))−1] in the exponent. A stride with an empty shorter fiber poses no issue.

If d has two primes p<q, both failure events (when present) have nonnegative covariance conditional on the current fiber. This follows from the [log-supermodularity proof](./euclid-riesel-deck-lift-period-deficit-association.md), which also applies at even orders: their two lower strides have join k and meet k/(pq), and the inequality is unchanged by normalizing on the k-fixed fiber. Hence the probability of neither is at least (1−q^(−2(p−1)))(1−p^(−2(q−1))). Both factors increase with either prime. The minimum clock supports are {3,5} for odd and {2,3} for even. To attain equality both reductions must occur, and both source-prime capped sums must be 1, forcing both prime exponents of d to be one. For d=pq and k=d, the two events are independent and the shorter strides always carry every seam, attaining equality.

If there are at least three primes, the union bound is already strictly smaller than the two-prime deficit. In the odd case the q=3 term is at most 35^(−4); for each integer q≥5 the bound is at most 15^(−2(q−1)). In the even case q=2 contributes at most 15^(−2); each integer q≥3 contributes at most 6^(−2(q−1)). Summing the geometric sequences proves the strict bounds.

For d=p^a and k=p^b with 1≤b≤a−1, the only possible loss is to k/p. If that shorter fiber is nonempty, its probability is p^(−2[(a−b)p^(b−1)(p−1)−1]), as follows directly by subtracting the two exponents. For odd p the maximum occurs at p=3, a=2, b=1. For p=2 the bracket first vanishes at (a,b)=(2,1); otherwise its minimum is one, only at (3,1) and (3,2). An empty shorter fiber makes the exact fraction 1. These cover every case.

The [all-layer Poisson law](./euler-riesel-all-layers-poisson-clock.md) gives a separate explanation of the dependence: a source prime can affect several other prime depths at once. The bounds here use the exact finite period law and say nothing about finding a Riesel covering.
