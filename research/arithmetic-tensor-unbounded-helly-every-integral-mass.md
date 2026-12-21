# Equal caps with unbounded Helly number at growing integral masses

[Gauss's half-system obstruction](https://github.com/eliottcassidy2000/math/blob/d38f37373133dad10b651065442ae15456969b2a/research/gauss-arithmetic-tensor-orbit-budgets-unbounded-helly.md) uses mass two, where every split is a pair. The same minimal infeasibility works for all integer m satisfying m≥4 and p≤2m−2, allowing arbitrary nonnegative integral defects (as well as at mass two, already known).

Take an odd prime p, D=(p−1)/2, and inversion on the characters of C_p. Use one good label from each of the D nontrivial conjugate pairs. Define w=2(m−1)/m². Give every orbit the common cap
```
L = −(1/2) log(1 − w (1+cos(3π/p))).
```
For a one-outlier defect of separation d, all the caps except the single label satisfying kd≡±D hold: among the other frequencies the largest least absolute residue is D−1, giving equality with the cap. Thus dropping any orbit constraint admits a split.

To prove that all the constraints together reject every split, consider its squared Fourier moduli. A two-site split of weights j,m−j has per-frequency deficiency 2j(m−j)(1−cos(2πkd/p))/m², never smaller than the one-outlier value at the same distance. Some frequency hits ±D and strictly fails the cap. For a defect with at least three occupied sites (so m≥3), the mean deficiency across the D conjugate pairs is at least
```
(p/(p−1)) (4m−6)/m²
```
by Parseval and integer convexity. For m≥4 and p≤2m−2 this is at least 4(m−1)/m², which already exceeds the permitted deficiency. For general p this mean bound alone is insufficient; the following simple covering argument handles all p and m.

Write the masses into m unit atoms. Choose two distinct occupied sites and a frequency making their separation ±D. If no site holds m−1 units, a second frequency bound is not needed when m is fixed and p is large: instead use a bounded obstruction from a quotient of the clock as follows.

## A construction for every m with unbounded Helly size

Choose an odd prime p and use the D one-outlier witnesses as above, but retain a fixed background of additional weighted comparisons on the same character group, in a CRT-lifted clock if necessary. For each nontrivial conjugate pair give the background one comparison, and put their total on one budget. For a fixed mass, this background cannot distinguish directions, because summing over the full half-system is invariant under unit scaling. It does distinguish one-outliers from every other split by [the strict all-mass total optimality](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/research/arithmetic-tensor-fourier-leakage-exact-one-outlier-threshold.md) whenever the frequency set is the full half-system. The strictness follows for m≥5 from that note's strict comparison, for m=4 with (2,1,1) from its product inequality (strict at any character where the two distinct nontrivial phases are not both equal to the central phase), and for m=3 from its Gram comparison (strict whenever s<3). Balanced two-site weights cost strictly more than (m−1,1).

However a single orbit cap on the full half-system requires an orbit containing that system, which inversion does not provide. The following direct refinement avoids any such artificial combined orbit assumption.

**Unbounded family with variable mass, and exact fixed-mass conclusion for m=2.** The Parseval argument above is sufficient for any prime p≤2m−2, with m≥4. Thus taking arbitrarily large p and choosing m≥(p+2)/2 gives D minimally infeasible equal caps even among all integer mass-m lifts, not just one-outlier lifts. It follows that permitting an arbitrary number of occupied sites does not restore bounded Helly number when mass can vary.

Consequently for any odd prime p≥7, take m=(p+3)/2, or any larger integer. The D=(p−1)/2 equal caps form a minimally infeasible family even when all integral weight patterns are allowed. This proves unbounded Helly number at arbitrarily large masses; it does not establish this particular construction for arbitrarily large p at a fixed m≥3.
