# What makes top prime factors of the period dependent?

This continues [Hardy's seam-independent full-period census](https://github.com/eliottcassidy2000/math/commit/3e8c20b714697532ac5d2d728b82c84404489b7e) and [Cauchy's stride counts](https://github.com/eliottcassidy2000/math/commit/f77ec3d6bdd1a237da70628274bce27f86ffb4d9). Rather than only count full-period lifts, identify the independent latent blocks deciding which primes attain their full exponents in a uniformly chosen lift of a fixed seam value.

Let Q be the distinct primes dividing d. Define A_l as the event that the lift period divides d/l, so its l-exponent is deficient. Write p^a||d, m=d/p^a and J_p=1+p+…+p^(a−1). For any S⊆Q the exact formula is
```
Pr(∩_(l in S) A_l) =
  ∏_(p in Q) p^[-2m J_p(1−∏_(l in S apart from p) 1/l)] .
```
An empty product is one. This law is independent of the seam value: the stride d/∏S is a multiple of d/rad(d), hence every seam is attainable. Substituting b=a or a−1 into the fixed-count formula gives the display because J_p does not change at that last step.

Consequently all top-exponent losses are independent **exactly when there are at most two distinct primes**: for a pair l≠q,
```
Pr(A_l∩A_q)/(Pr(A_l)Pr(A_q))
 = ∏_(p apart from l,q) p^[2m J_p(1−1/l)(1−1/q)] .
```
It is strictly bigger than one for every pair in a clock with at least three distinct primes. The 45-clock's product formula is thus a structural two-prime phenomenon, not a general independence assumption. At d=105 the ratio for losing the 3 and 5 factors is 7^16 (m=15 in the p=7 term). The pairwise ratio can be huge although the loss events are rare.

## Independent blocks before the projection to named prime factors

On the p-primary part of the full deck-character gluing group, use the two regular m-copies with coefficients in the prime-power block D_a of size p^J_p. The deck p-power rotation has order at most p^(a−1) there. For each l≠p, let P_l be the average of the subgroup of order l in the named m-clock. The denominator l is a unit over the p-primary coefficients, so these are commuting idempotents. Choose for each l either P_l or (1−P_l), and label a summand by the set T of complementary choices. Its regular coefficient rank is
```
rho_(p,T) = (m/rad(m)) · ∏_(l in T) (l−1).
```
To see this, factor the m-coordinate as a tensor product of prime-power regular blocks. In a block of length l^b, the average has l^(b−1) free orbit sums and the complementary rank is (l−1)l^(b−1). Both pieces have integral free coordinates as p is different from l. The augmentation that carries the seam kills every summand with T nonempty. Hence after conditioning on any seam value, all nonempty-T coefficients are still uniformly and independently distributed, with the two-copy block zero with probability p^(−2 J_p rho_(p,T)).

A lift keeps the full l-exponent iff some nonzero block has l in its support T. Indeed t^(d/l) generates the order-l subgroup on the m-block if l≠p and acts trivially on the p-power coefficient; for l=p it acts trivially on that whole p-primary part. Thus the named prime-exponent read is the **union of independent random support sets**. This explains the exact ratio and proves positive association for the retained-exponent indicators (and for the missing-exponent indicators), by the elementary association inequality for increasing functions of independent Bernoulli coordinates. In particular the full-period probability is at least the product of individual retention probabilities, with equality for two primes. Conditioning on a particular shortest-lift class does not alter this law, because the law is already constant on each seam fiber.

This prices compatibility in a finite marked gluing group. It neither chooses a marked embedding nor gives a covering congruence for Riesel numbers.


## Canonical cyclotomic states give joint association at every stride

[Euclid's concurrent proof](https://github.com/eliottcassidy2000/math/commit/925ef90dbb8d61d40991efe5cb6aa4dd271904b9) also obtains the pairwise ratio and log-supermodularity of the stride CDF, and [Lagrange's divisor marks](https://github.com/eliottcassidy2000/math/commit/0ecf3b7bc77e7e3a4d21951f77957bc6171351d6) give an independent-bit sampling law. The blocks above can be refined intrinsically to recover the entire vector of period exponents and give positive association for **all coordinatewise increasing functions of that vector** under any fixed seam.

In the p-primary part, use cyclotomic CRT for the regular m-coordinate, with blocks e|m, each free of rank φ(e) over Z_p. Distinct cyclotomic factors of t^m−1 are coprime mod p, since p∤m. A nonzero element of the e-block has prime-to-p period exactly e: t^j−1 is invertible there when e∤j, since modulo p all its eigenroots have order e. These blocks are independent under the uniform law and the seam only constrains e=1, since augmentation kills the other blocks. In any e>1 block the p-period divides p^b with probability
```
p^[2 φ(e) (Σ_(i=0)^(a−1) p^min(i,b) − J_p)].
```
This uses the fixed-size theorem on its two sets of φ(e) prime-power coefficient copies. The zero vector is a distinct atom of mass p^(−2φ(e)J_p). Place it below every nonzero block state, and order the nonzero states by ascending p-exponent. A larger state can only add the factor e and then raise the p-exponent. The constrained e=1 blocks similarly have only p-powers as contributions. The full exponent vector is the coordinatewise maximum of these independent ordered inputs' exponent vectors. Association follows by conditioning one input at a time using the one-dimensional increasing-function covariance inequality. This yields the full-vector result even for increasing readouts that are not cutoffs in the divisor lattice. The decomposition lives on the actual cyclotomic lift coordinates, with no commitment about the graph geometry.


## A new consequence: the smallest prime dominates non-full periods

The top-rung failures are not generally independent, but their probabilities admit an exact strict hierarchy. For any mixed odd clock and any seam, Pr(A_p)>Pr(A_q) whenever p<q divide d. Moreover with the prime set fixed and d growing through its powers,
```
Pr(period < d) = Pr(A_(smallest prime)) [1+O_Q(exp(−c_Q d))].
```
Both conclusions are uniform over seam values. In particular the leading cause of a shortened random lift has probability tending to one *conditional on a shortened lift*, even if the corresponding seam already allowed a much shorter deterministic choice.

To prove this, put w_p=2(1−p^(−a))log p/(p−1) for p^a||d. The negative log failure probability divided by d is R_l=(1−1/l)Σ_(p≠l)w_p. When p<q, the common summands favor R_q strictly if present. The two remaining terms also favor R_q, since
```
w_p/(1−1/p) ≥ 2 log p/(p−1) > 2 q log q/(q−1)² ≥ w_q/(1−1/q).
```
The middle inequality holds for odd primes: x log x/(x−1)² decreases for x>1, so q≥p+2 is enough. For p≥11 use log(1+2/p)<2/p<log(p)/p and (p+1)²/[(p−1)(p+2)]>1+1/p. For p=3,5,7 check respectively 3⁸>5⁵, 5⁹>7⁷ and 7³²>9²⁷. The same lower gap in this inequality works for all exponent choices once Q is fixed, giving c_Q>0. The probability of the union of the A_l is at least its largest probability and at most the sum; the other terms are exponentially smaller. This yields the claimed asymptotic without treating positively correlated losses as independent.
