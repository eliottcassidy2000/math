# The three largest delayed Collatz table overlaps

Continue the [distinct-table overlap maximum](https://github.com/eliottcassidy2000/abstract-structures/blob/c7454bdf2cfaf75bc5214e93d78c3afd590c2d62/concepts/same-address-descent/collatz-distinct-table-arcs-sharp-overlap-and-descent.md). Use table label m=4n+s, s=±1, and *raw* letters E=halving, O=3n+s. For t≥6 the three largest possible common quotient sizes of the start and endpoint tables are, in order:
```
11*2^(t-2)-9     E^(t-3) O E O
 5*2^(t-1)-3     E^(t-1) O
 5*2^(t-1)-27    E^(t-5) O E O E O.
```
Each is achieved on infinitely many seeds on both rails, and the displayed word is unique for its rank. In particular the entire range above 2.5*2^t contains only the previously identified exact maximum. No one fixed starting height can attain these three ranks for more than three choices of t: the initial E-run, followed by O, requires its valuation v₂(n) to equal t−3, t−1 or t−5, respectively.

## Proof

In a word with e halvings and o odd letters, write 2^e m_end=3^o m+s C with C≥0. The initial offset is zero. If the current denominator is 2^j, E sends C to C+2^j and O sends it to 3C+2^(j+1). Exchanging OE for EO increases the offset by 4*2^j, with all later multipliers positive and the subsequent denominator unchanged. With o fixed, a legal word has at least one E between consecutive O's. Every other E may be moved leftwards by these exchanges until the unique maximizer E^(t−2o+1)(OE)^(o−1)O is reached. The legality-preserving exchanges move a trailing E or an extra E from a gap containing at least two, sliding one gap left at a time. For o=0 the offset is 2^t−1. Iterating the recurrence for the maximizer gives
```
C_max(o)/2^t = 8(3/4)^o − 7/2^o − 3^o/2^t.
```
For o≥4 the first two terms are at most 67/32 and decrease, and for t≥7 this is below the displayed third value divided by 2^t. At t=6 four odd letters are infeasible. Among words with just one odd letter, C=4*2^a+2^(t−1)−3 when there are a initial E's, so every nonmaximal word has C<1.5*2^t. Among words with two odds, E^a O E^b O E^c has C/2^t=3/2^(b+c)+1/2^c+1/4−9/2^t, with b≥1. Every nonmaximal pair (b,c) gives C<2*2^t. The three-odd maximizer is thus the third of all words, with no tie. Any smaller word has quotient at most its offset; a proper divisor of any offset is at most half the first maximum, below the third value.

The quotient itself equals gcd(m,C). The listed values are odd, so the unique dyadic prefix residue of the listed word and the desired congruence m≡0 mod C can be met simultaneously by CRT. The parity constraint is simply the standard unaccelerated word read at the corresponding shortcut times, plus any obligatory trailing E after an O. No finite bound on the initial height is imposed. Exact replay of all 17,677 legal words of lengths 6 through 18 verifies the ranking and strict gap.

## Why it matters for return, and what it misses

If a window starts and ends at these ranked quotient sizes then m≥C. For t≥8, 2^(t−o)>3^o+1 for all three o, so m_end<m on both rails. In the three-odd family when t=6 or 7 the inequality 3^o−1>2^(t−o) instead gives growth on both rails. A large matched quotient is thus not automatically descent at all scales. Nor can a persistent mark be inferred: the only two intermediate odd gaps in the third family each have the prescribed raw structure O E, while the initial string can be arbitrarily long. This is complementary to the [three-address return study](https://github.com/eliottcassidy2000/math/blob/364127c874fbbcb11002bea878caf45359dde534/research/collatz-dynamic-ternary-endpoint-occupancy-logarithmic-gain.md); it tests a very high overlap, not every close return in height.
