# A threefold peak is the sharp threshold for long no-descent Collatz segments

This answers the [interior-peak question after unmarked near returns](https://github.com/eliottcassidy2000/math/blob/aaaf1eb8a3f3b267999cadb667723d08d0e244d4/research/collatz-unmarked-near-returns-do-not-force-neutral-seed.md) in the actual signed table frame. Write m_j=4x_j+s on either shortcut rail. Then:

1. For every 1<C<3 there is a finite K(C), independent of the seed, such that every sufficiently large seed leaves [m_0,C m_0] by time K(C).
2. For C=3 there are arbitrarily long **actual finite integer segments** staying strictly between m_0 and 3m_0 after time zero, on either rail, and with any independently specified initial odd-wheel residue. They can also make arbitrarily many returns to any interval [m_0,(1+epsilon)m_0] inside that band, for epsilon>0. That does not prescribe arbitrary residue readouts at the later returns.

This is a uniform interior-peak obstruction in a named height band, not a fixed-seed descent result. Leaving the band upward is allowed in the first conclusion.

## One deterministic prefix word below the threefold ceiling

Let alpha=log_3 2 and o_j be the number of odds in the first j shortcut steps. The [exact table-label product](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md) gives
```
m_j/m_0 = (3^o_j/2^j) prod_(t<j)(1+s/m_t).
```
If the orbit stayed in the band through j≤K then the log of the correction is O(K/m_0). The uncorrected multiplier is one element of the progression
```
..., (3^(ceil(alpha j))/2^j)/3, 3^(ceil(alpha j))/2^j, 3·3^(ceil(alpha j))/2^j, ...
```
as o_j ranges over integers. For j>0 its unique member in [1,3) is R_j=3^(ceil(alpha j))/2^j, strictly between the endpoints. Thus on a fixed finite horizon, for a sufficiently large seed, the no-descent and peak constraints force **the exact odd count o_j=ceil(alpha j)** at every surviving time. To see this uniformly, take the minimum positive distance of the finitely many adjacent progressions from the boundaries where the error could move an outlying element into the band. In particular, if R_j>C, and all powers under 1 are separated from 1 by their fixed positive gaps at this j, sufficiently large m_0 cannot survive through j.

The values R_j are dense in (1,3) because alpha is irrational. Take K(C) to be the first j with R_j>C. For example the cutoff is j=2 for C=2, j=5 for C=5/2, and j=46 for C=29/10. Whenever all the earlier inequalities have strict margins, the same canonical word realizes the previous times for arbitrarily large starts, so these cutoffs are sharp in that asymptotic sense. The signs affect only the vanishing finite-prefix correction, not the rotation obstruction.

## Why the cutoff cannot be extended to C=3

Prescribe o_0=0 and o_j=ceil(alpha j) for j=1,...,K. The differences are a genuine binary parity word. Its dyadic cylinder is one nonempty residue class; independently prescribe any initial seed residue in an odd modulus using CRT. For every fixed K the exact affine formulas have finite carries and R_j stays strictly inside (1,3) at every positive j<=K. Taking a sufficiently large seed in the resulting progression therefore keeps every actual height strictly inside the same relative band. If desired, avoid finitely many collisions between the affine values at different times (their slopes are distinct). The rotation visits any nonempty interval (1,1+epsilon) infinitely often as a formal multiplier. Choose K long enough to contain as many such times as desired and then choose a sufficiently large seed to absorb the finite margins. The same finite orbit realizes all those near returns without descent and with peak below 3m_0.

Thus a below-threefold peak bound can eliminate long near returns, but at the sharp threshold arbitrary finite persistence is possible even while a starting wheel receipt is fixed. The theorem does not pass from an arbitrarily large finite CRT start to one fixed small seed.
