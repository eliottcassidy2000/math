# Weighted missing residue dimension without uniform holes at every prime

Extend the [multiple-hole large-sieve bound](https://github.com/eliottcassidy2000/abstract-structures/commit/c56b6c6ca0469c26590dc0d1b49eb6ef7aba86cb) and the [unmarked tree lower bound on holes](https://github.com/eliottcassidy2000/math/commit/ad9d6679a523af3381dd4ba568b3b7bc59a22af9). Let an n-label tape of span ≤G(n−1) omit b_p residues at p, and replace b_p by min(b_p,B) for a fixed B. It is enough to know the holes through sqrt(n). Suppose, uniformly up to that scale, the truncated holes satisfy

    sum_{p≤y} b_p/p ≥ κ log log y − C.

Then log n=O_{B,κ,C}((G+1)^(1/κ)), for κ>0. There is no requirement for a uniform per-prime number of holes. For a switch bank it is enough that the same setting has these holes, or that the component lower bounds guarantee them uniformly.

## A short denominator-product proof

Take Q=floor(sqrt(n)), y=Q^(1/(4B)). Select squarefree q from the primes ≤y by including p independently with probability b_p/p. The normalizing partition function is

    Z_y = product_{p≤y} (1+b_p/(p−b_p)).

Indeed inclusion odds are b_p/(p−b_p). The expected log q is sum_{p≤y}(b_p/p)log p ≤ B(log y+O(1)), by the usual prime harmonic bound with log weight. For large Q Markov gives probability at least 1/2 that q≤Q. Therefore the squarefree denominator weight truncated at Q is at least Z_y/2. Also log Z_y = sum b_p/p + O_B(1): omit the finitely many p≤2B from the uniform expansion. Hence it is at least a constant times (log Q)^κ. Feeding this into the additive large-sieve inequality from the cited proof gives the claim. This replaces a uniform exponent or individual Euler-factor asymptotic with a weighted lower bound and a one-line truncation.

For instance, if every relevant prime has one hole and a subfamily of harmonic prime density δ has a second, with an O(1) error in its harmonic sum, then the exponent is 1/(1+δ). No CRT gluing of the actual forbidden residue values is needed beyond their being simultaneously missing for the same tape. If the lower density statement has o(log log y) error instead, the same argument yields log n=O_e((G+1)^(1/(κ−e))) for each 0<e<κ under a uniform threshold. Neither hypothesis is automatic for prime sequences or for different settings of a switch bank.
