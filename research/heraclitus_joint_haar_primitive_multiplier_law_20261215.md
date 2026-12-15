# The common Haar short line has a hidden multiplier with divergent mean

This extends [the joint depth diamonds](https://github.com/eliottcassidy2000/math/blob/83b2ec90057b0ddbdfc2278d80f753857d012e0f/research/absolute_shtuka_joint_prime_depth_diamonds_20261215.md) and [Euler's joint bad-probability calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797293793875799). [Hadamard's two completions](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5cc67d34b1748d9d66aa77aac6d757eefd3896cd/research/one-quadratic-norm-for-joint-prime-jets.md) show why the following Haar law is not forced by a finite jet.

Fix a finite nonempty set S of primes, choose independent Haar slopes c_p in ℤ_p, and optionally condition on any fixed finite tuple of digits. At depths t_p assemble the lattice of all congruences x+c_p y≡0 mod p^t_p and let D=∏p^t_p. For 0<e<1 call it bad when a nonzero vector has Euclidean length ≤e√D. The short vectors then share one primitive line (their determinant would otherwise be a nonzero multiple of D, and is ≤e²D). For its primitive vector w=(x,y), put d_p=max(0,t_p−v_p(x+c_p y)); the shortest joint representative is Mw with M=∏p^d_p.

As min(t_p)→∞, even through uneven depth grids, the bad probability tends to 3e²/π. **Conditionally on badness the d_p converge jointly to independent variables:**
```text
P(d_p=0) = p/(p+1),
P(d_p=j) = (p−1)p^(−j)/(p+1)    (j≥1).
```
Hence the actual short vector is primitive with limiting probability ∏p/(p+1), and the conditional mean of log M tends to ∑ p log(p)/(p²−1). In contrast, the conditional mean of M itself is asymptotic to
```text
(1/2) · ∏ [(p−1)/(p+1)] · ∏ t_p .
```
These are ensemble statements, not an almost-sure time-frequency assertion or a claim about the fixed S-unit slopes.

## Proof

For a proposed assignment d with 0≤d_p≤t_p, put X=e√D/M. If d_p<t_p and a line serves, then p∤y, otherwise its primitive x is a unit and its valuation is zero. For p∤y the probability of the required local valuation is p^(−t_p) at d_p=0 and p^(−t_p+d_p)(1−1/p) at d_p>0. At a terminal face d_p=t_p the upper bound p^(−t_p+d_p)=1 holds even when p divides y. The crude disk count O(X²) when X≥1 (and zero otherwise) therefore bounds the mass of every assignment by C e²/M. Conditioning on a fixed old jet increases this bound by at most a fixed factor.

Write D₀=∏p^n_p for the old precision product. Away from the top faces t_p−d_p≤n_p, every contributing line has p-unit y at each p, satisfies the old CRT congruences, and has its conditional probability increased by D₀. The count of unoriented primitive lines of norm at most X meeting those conditions is asymptotic to
```text
(3X²/(πD₀)) · ∏ p/(p+1).
```
Indeed at p∈S the two conditions have density (1−1/p)p^(−n_p), which replaces the ordinary p-primitive factor 1−1/p². For the remaining primitive tests use Möbius inversion over divisors coprime to ∏p: multiplication by them preserves the specified congruences. Counting in the finitely many fixed residue classes incurs O(X+1) disk error before inversion and O(X log(2+X)) after it. The area is πX²; the full primitive density is 6/π², and orientation divides by two.

For every fixed d the resulting mass converges to (3e²/π) times the product of the displayed local probabilities. The bound C e²/M is summable over all d even after inserting log M. This proves the bad probability, the law, and log-cost convergence. The limiting M has finite α-moment exactly for α<1.

For the ordinary mean, multiply the mass of each d by M; the factor 1/M now cancels. The contributing cells lie in the box [0,t_p] cut by ∑d_p log p≤(1/2)∑t_p log p+log e. The hyperplane through the center cuts the volume in half. Remove the low and high faces d_p=0 or t_p−d_p≤n_p and the slab where 1≤X<exp(√min t_p). This removes o(∏t_p) cells: slicing a slab of width B along the coordinate with largest t_p gives a bound O_S((1+B)∏t_p/max t_p); any fixed-width face has O_S(∏t_p/min t_p) cells. The same slice bound controls grid rounding. The removed cells contribute negligibly by the uniform bound on mass times M. On each of the remaining (1/2+o(1))∏t_p cells, the weighted mass is uniformly (3e²/π)∏[(p−1)/(p+1)]+o(1), since X grows uniformly and no boundary valuation is being used. Summing and dividing by the bad probability proves the mean formula.

**Interpretation.** Joint normalization preserves the scalar shortness probability while the marked multiplier changes when a prime is added. Further, a bounded mean logarithmic charge can coexist with a mean raw multiplier growing as the product of the depths. This is the cost of erasing the scale *after* the local congruences have genuinely been assembled, distinct from the issue of identifying separate local marks beforehand.
