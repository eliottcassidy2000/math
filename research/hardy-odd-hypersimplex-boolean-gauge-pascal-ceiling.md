# A Pascal ceiling for Boolean gauges of odd hypersimplices

[Shannon's spectral ladder](https://github.com/eliottcassidy2000/math/blob/3eb1770048a2d7a1d53e8404e59016d922e8575a/research/shannon-odd-hypersimplex-gauge-coordinate-eigenspace-rigidity.md) separates the regular gauges of the middle hypersimplex into distinct odd Johnson layers. The spectral layers exist over the reals, but most cannot carry a sign gauge at certain half-weights. This gives a new 3→5/Fermat restriction without using the arithmetic primality of a Fermat number.

Let m≥3 be odd, L the number of binary digits of m, and j the Johnson level of the ±1 vector of a regular switching gauge. Then
    j ≤ 2m+1−2^L.
Equivalently, a regular gauge in any odd level j above this ceiling is impossible, not merely unclassified. For m=5,9,17,33,… (all m=2^a+1 with a≥2), only levels **1 and 3** are possible. All such half-weights include the Fermat-number rungs 5,17,257,65537. Level 1 gives the named coordinate gauges already classified by Shannon. Level 3 is a remaining possibility, not constructed here. For the highest level j=m the necessary condition is that m be a Mersenne number (all binary digits one); it is not a sufficiency claim.

## The integer obstruction before any eigenvector search

Extend the sign vector antisymmetrically to all m-subsets A of [2m], obtaining f(A)∈{−1,1}. At level j it is orthogonal to all lower containment layers. Thus for every i<j and every fixed i-set I,
    Σ_(A⊇I, |A|=m) f(A) = 0.
The number of summands is binom(2m−i,m−i). It must be even: the formal real cancellation must actually split this fiber into equal numbers of positive and negative signs.

Write k=m−i. Lucas's binary rule, or the no-carry test for binom(m+k,k), says that this binomial is odd precisely if the bitwise AND m&k is zero. The largest such k in [0,m] is
    k*=(2^L−1)−m.
Indeed it uses every unoccupied bit below the leading bit, and it is below that leading bit while m is at least that large. Thus the smallest i with an odd fiber is i*=m−k*=2m+1−2^L. At or below that boundary the integrality test gives no further obstruction; above it orthogonality to the i*-containment layer would require a zero sum of an odd number of ±1 values. This is the sharp cutoff for this specific containment-parity test.

## Concrete rungs

- m=3: the top is allowed by this test, and the slab actually has its six non-coordinate cubic sign gauges (in addition to the six coordinate gauges).
- m=5: the top sees a fixed triple, with binom(7,2)=21 completions. Therefore the row-sum eigenvalue −15 from level 5 cannot occur in a regular sign switch. The only candidates are the coordinate value −5 and the level-3 value +9.
- m=9 or 17: a fixed triple already gives an odd fiber (binom(15,6), respectively binom(31,14)); every level ≥5 is excluded. At a Fermat rung m=2^a+1 in general, this witness is binom(2^(a+1)−1,2^a−2), whose upper binary digits are all one.

The same Pascal no-carry rule that governs the binary Gilbreath lane thus gives a *deterministic* exclusion for full integral sign gauges. It does not assume a distribution on prime gaps, identify the surviving cubic gauges, or assert a criterion for Fermat primality.
