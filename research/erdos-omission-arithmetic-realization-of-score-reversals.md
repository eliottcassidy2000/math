# Realizing finite-score crossings with one arithmetic bit and an auxiliary residue mark

[Euler's sharp crossing theorem](https://github.com/eliottcassidy2000/math/blob/cee8704c085d1a2df751db04e294484f91646be3/research/euler-omission-finite-score-information-crossing-sharp.md) constructs abstract finite score laws. They can be realized as scores of arithmetic valuation reports in the exact first-cutoff model, with independent randomized remapping of one bit. If an auxiliary prime residue may be read instead of drawing a coin, deterministic reports approximate those laws arbitrarily closely, preserving any finite collection of strict reversal brackets. The distinction is exact surrogate crossings versus actual counting errors at a finite cutoff.

## An exact one-bit transport

At any chosen conditioning prime take a nonblind binary report T, whose baseline two scores are -u and v, u,v>0, with mean zero. A report's score is its signed cutoff coefficient divided by its baseline mass. If T is postprocessed by a fixed stochastic matrix into label J, the score for J is the baseline conditional expectation E[T score | J], simply by summing the masses and their corrections with the same coefficients.

Conversely any centered finite law with masses w_i at b_i in [-u,v] is realized. Prescribe the two joint masses for outcome i by
```
 w_i (v-b_i)/(u+v),   w_i (u+b_i)/(u+v)
```
at input scores -u and v respectively. They are nonnegative, sum across outcomes to the correct centered binary input masses, and give output score b_i. Divide each input column by its mass to get the actual remapping matrix. In particular Euler's symmetric grid and its small perturbations can be chosen strictly inside this interval as well as inside the positivity range of the nominated cutoffs. His interpolation then gives any finite list of prescribed simple reversals in the exact model, using a randomized recoding at just one marked prime. The counting law for the actual incidence census still has its exponentially smaller-in-L error; no equality at an integer cutoff is inferred merely from an affine crossing.

## A deterministic arithmetic coin after an auxiliary unit mark

Fix an odd auxiliary prime l distinct from all test and conditioning primes, and condition in **both** comparisons on l not dividing the rung n. The unit class of n modulo Q=l^j is uniform, and independent of the marked valuation reports, through the two leading counting terms. This follows without a prime-distribution hypothesis. Indeed for a nonprincipal character chi modulo fixed Q the divisor hyperbola gives
```
sum_(m<=Y) tau(m) chi(m) = O_Q(sqrt(Y)),
```
since each inner character sum is bounded by Q. The identity 2^omega(n)=sum_(d²|n) mu(d) tau(n/d²) then gives O_Q(sqrt(X) log X) for the twisted incidence sum. A restriction at a fixed distinct prime (an exact valuation or a fixed tail bit) just convolves with a local multiplier absolutely summable with weight n^-1/2, with coefficients twisted by chi at that prime. The negative lane's factor 1+2^(1-s) gives an extra finite shifted term. The same error holds for the fixed tuple of marks. Orthogonality thus divides the principal-character count and its secondary coefficient equally among all unit classes. After conditioning on the auxiliary unit mark, the common scalar denominator is shifted as in the named conditional law (the same shift in both comparisons); no new score belongs to the uniform residue read.

For each binary input, allocate its phi(Q) unit classes to output labels in the desired proportions, rounded to multiples of 1/phi(Q). This deterministic remapping approximates each conditional probability with error O(1/phi(Q)) for a fixed finite label bank. Its output masses and scores converge to those of the desired randomized remapping on every positive-mass label. Therefore the exact information curves at any finite set of admissible cutoffs converge as well. In particular choose two bracket endpoints on opposite sides of each prescribed simple crossing: for all sufficiently fine fixed auxiliary modulus the arithmetic reports preserve the signs at every endpoint in the surrogate and hence retain a reversal in each bracket. This does not promise exact placement after rounding, unconditional use of the auxiliary residue, or survival of a sign when the arithmetic remainder exceeds its margin.

The operation keeps one marked arithmetic bit and reuses a distinct unit residue only as a finite choice register. It concerns counts of limiting omission-ladder incidences, not cryptographic entropy or unrestricted Erdős problems.
