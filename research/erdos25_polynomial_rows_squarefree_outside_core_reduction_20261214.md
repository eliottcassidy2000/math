# Polynomial-root rows: discard all deep outside-prime incidences at negligible cost

Let Erdős #25 rows modulo m choose one residue a_m, with each residue a root modulo m of one in a fixed finite list of nonzero integer polynomials. Each row activates at its arbitrary fixed time T_m≥m. Fix a finite core containing the discriminant, leading-coefficient and content primes of the squarefree reductions of these polynomials. Then the following are equivalent, in the sense of approximation by a family with uniformly vanishing error:

1. Establish the desired density equality for the original row system.
2. Establish it for each system obtained by retaining only rows **squarefree outside a suitable finite, growing core**, with no restriction on prime exponents inside that core.

More precisely, discard rows having p²|m for some p>Y. There is a minor additional hypothesis for repeated polynomial factors: the polynomials themselves must be squarefree over Q for the p² cutoff as stated. For a general list use p^L|m with L=1+max multiplicity, obtaining outside exponents at most L−1 instead. Then the upper natural density of the integers whose membership changes, and the Haar mass of those changed memberships, are both O(1/Y), with constants depending on the list. In particular the conclusion about existence needs only an increasing sequence of Y at which the truncated system has a density. This reduction does not claim such densities for unconstrained squarefree supports.

## Count actual activated rows, not just abstract cylinders

At a good prime p, reduction of every squarefree factor has only simple roots and different factors have disjoint root sets. For the squarefree-list case, a changed hit n≤X must be a root of one listed polynomial modulo p² for some p>Y with p²|m. Activation ensures p²≤m≤n≤X. Hensel gives at most a fixed number H of root classes for each such p. The union therefore contributes at most
```
H X ∑_(p>Y) p^(−2) + H·π(√X) = O_F(X/Y + √X).
```
The same union in Haar measure costs at most O_F(1/Y), even before activation. In the multiplicity case, the first surviving p-adic factor must occur to order at least ceil(L/e)≥2, with e its multiplicity; the same bound applies, since p^L|m also implies p²≤X. This proof needs no uniform estimate for squarefull values of F(n): the row-modulus cutoff forbids the potentially troublesome p>√X range.

If each finite-core truncation satisfies natural density = Haar measure, their densities tend to the full Haar value, since the symmetric differences of both the integer sets and the Haar sets have the bounds just proved. Squeezing gives density equality for the original system.

## Effect on overlapping prime packets

In the [fractional-overlap theorem](https://github.com/eliottcassidy2000/math/blob/5b1a2f17db677543b49b36d3a1f5c8f55401358f/research/erdos25_natural_density_fractionally_overlapping_prime_packets_20261214.md), it therefore suffices for polynomial-root systems to check the packet criterion on the shallow-exponent truncations; the neglected rows may use arbitrarily many overlapping prime packets. In the squarefree truncation the per-coordinate comparison sum on exponent vectors is exactly 1+p^(−1/2) (the only two states are 0 and 1), in place of the unrestricted geometric two-sided bound. Unbounded exponents on the finite core are already handled by the periodic p-adic null-tail condition in that theorem.

The distinction is the same as in the [early-activation reduction](https://github.com/eliottcassidy2000/each-problem/blob/4974316593c946b36abdc9fc5bf0a8a09662dbeb/erdos-25/polynomial-root-activation-delays.md): a single integer hit carries an activated modulus, which supplies a physical scale not visible in the unactivated profinite picture. Here that scale makes all deep outside coordinates cheap, regardless of their pairwise packet geometry.
