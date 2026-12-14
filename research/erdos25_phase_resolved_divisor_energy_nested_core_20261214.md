# Phase-resolved divisor energy works even when every finite core fails

In the activated congruence sieve of [Erdős #25](https://www.erdosproblems.com/25), retaining the residue phases gives an exact finite variance, not just the [maximal zero-residue energy](https://github.com/eliottcassidy2000/math/blob/21bd9425cde0bb80e65e8b6141c481ca4565c25b/research/erdos25_divisor_energy_unbounded_prime_supports_20261214.md). There are systems of unbounded prime support with avoidance density zero for arbitrary finite delays, even though **no fixed finite core, and no nonnegative weighting of the remaining tail rows, can make the unmarked energy small**. The example uses arbitrary residues; it is not a polynomial-root example or a resolution of unrestricted #25.

## The conductor and the residue phase both matter

For a finite set of rows indexed by m, let a_m be their residues, w_m≥0 any weights, and let Z=Σ_m w_m 1[x=a_m mod m] on uniform profinite integers. Its mean is W=Σ_m w_m/m. Orthogonality of primitive additive characters gives
```
Var Z = Σ_(d≥2) Σ_((h,d)=1) | Σ_(d|m) (w_m/m) exp(−2πi h a_m/d) |² .
```
For a row, expand its indicator into the m additive characters of Z/m, each with coefficient exp(−2πi h a_m/m)/m. Regroup terms by exact conductor d and apply Parseval on the least common multiple of the moduli. Thus the magnitude-only energy drops the phases on exactly the fibers where cancellation may occur. In the zero-residue assignment all phase factors are 1, attaining the unmarked expression. If Var Z/W² is small along any sequence of finite batches (an exhaustion is unnecessary), their avoidance probabilities are small by Chebyshev. After their finite delays, each batch is periodic and provides the same upper-density bound on the full avoidance set.

## A nested core that the phase read removes

Take nested squarefree d_j, with d_j the product of the first j primes of some infinite prime list. Reserve a disjoint infinite list of leaf primes with divergent reciprocal sum; for example split the primes into two subsequences each with divergent reciprocal sum. At stage j and for each r mod d_j, choose a finite private set Q_(j,r) of reserved primes, distinct across all pairs (j,r), with total reciprocal weight λ_(j,r) in [j,j+1]. This uses only divergence, since finitely many pools have been chosen before a given pool.

Use moduli m=d_j q for q∈Q_(j,r), with forbidden residue r mod d_j and zero mod q. Moduli are distinct and their numbers of prime factors tend to infinity. On conditioning on x mod d_j exactly one pool is active. Its independent leaf hits have mean λ_(j,r) and variance ≤λ_(j,r). Therefore the unweighted stage has mean ≥j and variance ≤j+1+1/4 by the law of total variance, the 1/4 coming from the range of the conditional means. With weights 1/λ_(j,r) on each pool the conditional mean is exactly 1 and the variance is at most 1/j. In either form the phase-resolved criterion certifies density zero under arbitrary finite delays. In fact stage avoidance itself is ≤exp(−j) by the conditional CRT product.

Now freeze *any* fixed finite set of prime coordinates, and remove its powers from the residual row moduli (discard rows incompatible with the chosen cylinder). Choose a prime p in the nested core sequence outside that fixed set. All sufficiently late residual moduli, on every compatible cylinder, are divisible by p. So for **every** nonnegative choice of weights on the late residual rows,
```
D_unmarked / W² ≥ φ(p).
```
This just uses the summand with d=p. The elementary finite-prime deletion variant of the unmarked test also has no tail to use after removing such a prime: it removes all late rows. More starkly, the assignment of zero residues to the same moduli admits at least all integers outside the first prime's zero class. Thus no criterion based only on this support family can certify zero avoidance for both labelings.

The [shared thin-anchor spectrum](https://github.com/eliottcassidy2000/math/blob/b2d9b0d3eae9eef3e02c9f1ff37c6da8daff1883/research/erdos25_thin_anchor_dense_density_spectrum_20261214.md) uses a synchronized leaf sign to preserve a conditional density parameter. The present example does the opposite operation on the anchor side: spread the conditional mean evenly over *all* named classes of a growing core to cancel the phase-sensitive energy. It answers a different question from the [sparse exception charging card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md): the shared support here is not cheap to remove, but it has zero contribution to the conditional mean variance after normalization.
