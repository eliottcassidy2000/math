# Rule 90 distance marginal: all integer collision orders

The [two-draw carry comparison](https://github.com/eliottcassidy2000/math/blob/46226a408ab132562daf423b2e3b54708b2c7a4b/research/rule90-strip-distance-marginal-carry-collision.md) extends to q independent draws for every integer q≥2. Only the **number of carries equal to one** has to be retained. Define the (q+1)-square integer matrix
```
A_q(i,j) = 1{j≥i} binom(q−i,j−i) + 1{j≤i} binom(i,j),
0≤i,j≤q.
```
Then the exact probability that all q conditioned distances lie in the same level-n dyadic interval is
```
3^(−qn) · (binom(q,0),…,binom(q,q)) · A_q^n · e_0.
```
In particular the order-q dyadic Rényi dimension is
```
D_q = log₂(3^q/ρ(A_q))/(q−1).
```
For q=3 the Perron eigenvalue is exactly 7, so D₃=(1/2)log₂(27/7)≈0.973766. The q=2 matrix compresses by carry reflection to the earlier two-state formula. Approximate D₄,D₅ are 0.968293,0.963650.

## Proof

Condition on a named initial carry vector with i ones. If all emitted digits are zero, every incoming one stays one, and any j−i of the q−i zeros can become ones; each choice costs 3^(−q). If all emitted digits are one, all incoming zeros stay zero and choose j of the i incoming ones to stay one. This gives the two terms in A_q, including both labels when j=i. Initial independent fair carries have binomial occupancy weights divided by 2^q. The half-triangle conditions require all final carries zero (select e_0) and divide by the probability 2^(−q) of all these conditions. The factors of two cancel exactly. The matrix is strictly positive, so its Perron eigenvalue controls the count asymptotically. For q=3, permutation plus reflection reduces the positive eigenvector to endpoint and interior values: acting on their two values gives [[3,6],[2,4]], whose positive eigenvalue is 7. This works for every dyadic resolution, not just a limiting approximation.

The collision calculation is for geometric occupancy in an additive Rule 90 control. It makes no claim about the stationary Rule 30 center or actual-prime gaps.

The three-draw formula is even exact as a single geometric progression after level 1: **P₃(n)=(1/3)(7/27)^(n−1)** for n≥1. The binomial initial row is reflection invariant, so replace e₀ by (e₀+e₃)/2 before applying the two-state quotient. That quotient satisfies Q²=7Q and the one-step numerator is 9. At level zero the probability is 1.