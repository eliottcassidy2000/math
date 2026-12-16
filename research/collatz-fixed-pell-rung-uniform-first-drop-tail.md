# A uniform first-drop tail on one fixed square-join Pell rung

Fix the marked (32,32) pair, any fixed rung k≥12, and one of the explicit exponent progressions with the [dyadic isometry](https://github.com/eliottcassidy2000/math/blob/5b089f778bb2c8ed9cb4c24f68b60a4c141bc993/research/collatz-sharp-square-join-every-rung-dyadic-isometry.md). Its seeds n_j grow exponentially in j. On the fixed parity prefix of length m₀=3k+3 the coefficient does not drop. Write U_q for the number of q-bit continuations that survive through every prefix; let H=H₂(log₃2).

The [limiting tail law](https://github.com/eliottcassidy2000/math/blob/5e7a8ac87221e4e3f16d37440a2f3de5aa623fc6/research/collatz-pell-rung-first-drop-tail-logarithmic-density.md) specified U_q/2^q at each fixed q. Two improvements are available: the exact power of q in that probability and a uniform finite-sample estimate when q grows with the sample.

## The probability has a ballot prefactor

For this fixed rung,
```
U_q = Θ_k(2^(qH)/(q+1)^(3/2)).
```
The upper bound is the [centered ballot estimate](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md), with the fixed starting credit a₀−αm₀ where α=log₃2. The lower bound uses only words of weight ceil(αq). Each cyclic rotation class has a representative whose centered partial sums never go negative: start after a minimum. There are at least binom(q,ceil(αq))/q such representatives, and binomial Stirling bounds give the stated order. Fixed initial credit only helps them survive. Thus the limiting tail has the factor q^(−3/2), not merely the rate 2^(H−1).

## Uniform count among E consecutive Pell seeds

Let N(E,q) count seeds among the first E valid terms of the fixed progression that have no actual first drop by step m₀+q. Then
```
N(E,q) = E U_q / 2^q + O(U_q + q + 1).
```
The dyadic isometry assigns each surviving continuation exactly one residue class of the progression parameter modulo 2^q. In E consecutive parameter positions its count differs from E/2^q by at most one. The coefficient-tail tally therefore differs from E U_q/2^q by at most U_q. The actual tail can differ only at a seed whose first contracting prefix did not yet produce a drop. By the [affine cutoff](https://github.com/eliottcassidy2000/math/blob/06de830b321191efa362cbce5ce4a11ff5d52c87/research/collatz-split-compactification-survivor-boundary.md), every such seed is at most (m₀+q)2^(m₀+q)/3. Since the Pell seed grows exponentially in its parameter, the count of all samples below that height is O(q+1), uniformly in E. Removing the fixed initial finite defects contributes only O(1). No mixing assumption is used.

For 2^q=o(E), the formula is a relative asymptotic: the residue error is o(1) relative, and the affine-error count is negligible as the main term is at least of order E^H/(log E)^(3/2) in this regime. At the natural scale q=floor(log₂ E), the first E positions contain one or two full occurrences per class, giving
```
N(E, floor(log₂ E)) = Θ_k(E^H / (log E)^(3/2)).
```
Since E is of order log X for maximum seed height X on a fixed Pell progression, this is Θ((log X)^H/(log log X)^(3/2)) survivors at a first-drop horizon of order log log X, **with both original square joins retained**. It does not exclude a single arbitrarily persistent positive seed. The connection to the horned-sphere marking is that all these counts keep the mark of the actual first crossing rather than replacing it by the later merged tail.
