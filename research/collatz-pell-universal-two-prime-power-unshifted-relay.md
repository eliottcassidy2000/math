# Two unshifted prime-power reads always suffice for a Pell relay

[Euler found two smaller folded primes with different reflection centers](https://github.com/eliottcassidy2000/math/blob/84dbb67603c3dfc91a4dd81d644b8fa8cbfdfe13/research/collatz-pell-94860329-relay-and-two-smaller-folds.md) on the 3,162,011 board. There is a uniform existence theorem behind this: **for every odd prime q in the relay construction, either one primitive prime-power read is injective, or two such reads of the same raw seed are jointly injective.** They need no sign bit, shifted probe, or changed seed. The word “prime-power” is essential to this proof; it does not assert that two residue-field reads always suffice.

## Symmetric cyclotomic modulus and its allowable folds

Set U=5+2√6 and α=6+√6. Fix an odd prime q≥37643 as in the [marked relay tower](https://github.com/eliottcassidy2000/math/blob/9c7af23c430e645e3518b8b40ea55bdc01078006/research/collatz-pell-unbounded-one-bit-relay-towers.md), and put m=(q−1)/2. Use the integer
`
 S = 1+Σ_(j=1)^m(U^j+U^(-j)).
`
Every prime factor p is good, strictly larger than q, and has unit order exactly q in the residue field as in the marked argument. Moreover U^q=1 already modulo each full prime power p^a||S, by (U−1)U^mS=U^q−1. Thus their finite exponent domains are the common q-cycle, even at full p-adic precision. For the exact relay choose the fixed preceding marks so e ranges freely modulo q; all readings below are functions of the same B and hence the same seed.

For p^a||S, suppose two distinct exponent phases have the same B mod p^a. Reducing mod p gives the same X², hence the same Y² by the norm equation. Neither coordinate can vanish at a true collision: with a zero coordinate the only sign alternatives are the state itself and its overall negative, the first corresponding to the same phase and the second not in the odd-order subgroup. For units at an odd prime, equality of two squares mod p^a implies equality up to one sign mod p^a. The surviving collision must therefore be conjugation or minus conjugation, so
`
           U^(e+f) = ±(7−2√6)/5  mod p^a.
`
At most one sign can occur at a given prime power, because the subgroup is odd. Thus this p^a read either has no reflection, or has one reflection center in Z/qZ: the sum e+f of any two unequal phases in the same fiber. Two reads with different centers are immediately jointly injective.

## All reflections cannot have the same center

Suppose every full prime-power factor of S folds with one common center c. Choose its representative with −m≤c≤m. At each p^a||S, the relation above forces the imaginary coefficient of (7+2√6)U^c to vanish mod p^a, regardless of the sign. That integer coefficient must therefore be divisible by S.

Write U^j=A_j+D_j√6 for j≥0. The symmetric sum is exactly S=A_m+3D_m, as follows by summing the geometric progression. The offending coefficient at c is 2A_|c| + 7 sign(c) D_|c|. There are three cases:

- If |c|<m, its absolute value is at most 2A_(m−1)+7D_(m−1), strictly below S=11A_(m−1)+27D_(m−1). It is nonzero: if the coefficient were zero, (7+2√6)U^c would be the rational integer ±5 by its norm, making U^c=±(7−2√6)/5, not integral in Z[√6].
- If c=m, the coefficient equals 2S+D_m, strictly between 2S and 3S.
- If c=−m, it equals 2A_m−7D_m, nonzero and of absolute value less than S. Indeed √6<A_m/D_m≤5/2 for m≥1, by the norm-one equation and D_m≥2.

None is divisible by S. This contradiction proves the theorem: either an individual prime-power factor is injective or two factors have different centers. The same argument also shows directly that the one composite read B mod S is always injective on the q phases. For a small illustration q=7 has S=1079=13·83; the 13-read folds at center 4, while 83 already reads all seven phases.

## Interpretation

This removes the sign bit throughout an arbitrarily long finite marked relay chain at the cost of at most two **unshifted** prime-power reads per link. In a two-prime link one may choose any regular coarse phase at a relay intended for continuation: at most four of its q phases have a zero coordinate, and the prior exponent constraints leave all q phases free. The other read does not change the seed. In particular the proof applies to the same exact square-join family and preserves its two first meetings at sufficiently large representatives. It is not a bound on the least primes in the relay, an infinite list realized by one seed, or a Collatz descent theorem.
