# Arbitrarily many primewise layer optima on one marked board

Extend [Hadamard's 2-adic/3-adic incompatible layers](./absolute-shtuka-source-fractional-height-common-layer-test.md). For every even N=2m≥4, one ordinary ordered matrix and one vector of fractional column masses can have **N−1 designated prime optima**, each individually equal to one valuation unit. Their common-law valuation vectors are exactly the simplex of nonnegative coordinates summing to one. Thus the best common price at the designated primes is max log p, while optimizing the designated primes separately gives sum log p. The distinction is entirely on the original columns and one rank-increment law; this is not a counterexample to the source height axiom.

## A factorization of the named missing pairs

Index the coordinate axes by ∞ together with the cyclic group of order N−1. For each a in that group, let matching M_a contain {∞,a} and the m−1 pairs {a+i,a−i}, 1≤i≤m−1. This partitions the edges of the complete graph into N−1 perfect matchings: for two finite labels x,y the midpoint a=(x+y)/2 is uniquely defined because N−1 is odd. Thus every missing pair belongs to exactly one named matching.

Choose distinct primes p_a≥m. For prime p_a give the m pairs of M_a distinct residues modulo p_a. Within a pair use lifts modulo p_a² differing by p_a (one endpoint gets r, the other r+p_a). Apply the Chinese remainder theorem to choose integers t_i for the N axes respecting all these named lifts. Every pair i,j satisfies
```
v_(p_a)(t_i−t_j) = 1 if {i,j} belongs to M_a, and 0 otherwise.
```
In particular all t_i are distinct, and every designated prime pays exactly the indicated valuation, not an unknown extra digit.

Use the marked matrix [I_N | 1 | t] with the two final original columns ordered as shown. A layer begins with all axes except one missing pair i,j. The all-ones column adds rank one and t adds the last rank because t_i≠t_j. The ordinary retained determinant is ±(t_i−t_j). Each coordinate axis's expected rank increment is 1−2/N under a uniform missing edge from any perfect matching, while both final columns have increment one. This is the fixed prescribed mass vector.

## Exact law at the chosen primes

Any common layer law with these masses necessarily misses exactly two axes almost surely: in this model at most two axes can be missing for the two extra columns to complete the span, while the expected number missing is two. Its designated prime valuation vector is `z_a = Pr(missing edge ∈ M_a)`, and Σ z_a=1. Conversely, choose any simplex point z, then select M_a with probability z_a and a uniform edge within it. All axes retain the same prescribed masses, and the resulting valuation vector is z. Therefore independent local maxima are the all-ones report (one per prime), but the true common-law report is precisely the simplex.

This exact price statement is **restricted to the designated primes**. The CRT lifts can introduce other primes in the differences, so no assertion is made about the unrestricted sum over all primes for this construction. For N=4 the three matchings give the usual four-vertex pairing cube's three named cell types; here the full one-factorization supplies the arbitrary-size substitute.

The [optimal conditioned matching model](./absolute-shtuka-source-height-optimal-transport-conditioned-matching.md) keeps the signs and the joint matching law for one fixed layer. The obstruction above is earlier: which missing pair is actually sampled jointly across primes. The [named-prime Helly construction](./absolute-shtuka-original-column-prime-helly-binomial-sharp.md) isolates original-basis witnesses by CRT, but tests fixed bases rather than fractional laws. The [projective synchronized quota obstruction](./absolute-shtuka-rank-two-synchronized-quota-plucker-obstruction.md) instead ties integral pair determinants by a Plücker relation, not by equimarginal probabilities.
