# A relative endpoint quotient certifies sparse breaks, and forces an early dip

Use the full signed table moves E:m→(m+ε)/2 and O:m→3m+2ε on m=4n+ε. Fix a genuine segment with o≥1 odd moves and e even moves, and let G be the gcd of its two endpoint table orders. Normalize G against the largest quotient **at these same counts**, not against 2^(e+o). Write z=3/2, a=e−o+1 (the number of spare halvings), and
```
C_* = 8·2^e z^o − 7·2^e − 3^o .
```
This is the fixed-count maximum from the [overlap spectrum](https://github.com/eliottcassidy2000/math/blob/943cd818acf2dda0b3e47530a3bbd8ecee9c6e2f/research/collatz-signed-modular-table-exact-overlap-spectrum.md).

* If the segment has b broken 00 gaps (even numbers of halvings between consecutive odds), then
```
G/C_* ≤ (2/3)^b (2−(3/4)^b).
```
Thus even when o is large, an observed fraction δ certifies at most log_(3/2)(2/δ) broken gaps. In particular a quotient at least 5/6 of C_* rules out even one break.
* If h is the number of initial halvings, the stronger directional observation is
```
G/C_* ≤ 1 − (1−2^(−(a−h)))/3.
```
For δ>2/3 this forces h≥a−log₂(1/(3δ−2)). A long comparable-height return has many spare halvings, so a quotient this large certifies an early descent, **not** a long stay above the starting height. At fraction 5/6 or higher all spare halvings are initial (strictness follows from the proof).

The first result applies to an actual shared quotient and can put a supplied orbit block in the sparse regime of the [moment decoder](https://github.com/eliottcassidy2000/math/blob/8677d605da50d831730bc9254b3267c6287637cb/research/collatz-variable-macro-sparse-recovery-from-slope-one-moments.md). It does not assert that an escaping orbit supplies such a quotient.

## Proof at fixed counts

Count the odd moves backward and let λ_j be the number of even moves after the j-th such move, j=1,…,o. Its excess s_j=λ_j−(j−1) is nonnegative. The positive endpoint carry is
```
C = 2^e [1 + 4 Σ_(j=1)^o z^(j−1) 2^(−s_j)] − 3^o,
G = gcd(M_start,C).
```
This is the same named sum used for the [absolute broken-gap envelope](https://github.com/eliottcassidy2000/math/blob/f5cd3c25fed64fc4dc56bdafb6e65f13b07d4c9b/research/collatz-endpoint-quotient-sharp-broken-gap-budget.md). With b breaks the rightmost j odd moves have at least max(0,j−o+b) breaks between them, so s_j is at least that value. All lower bounds are realized together by putting the b breaks at the *earliest* internal gaps, using two halvings in each, and keeping all remaining spare halvings at the beginning. Summing the geometric series gives
```
C ≤ 8·2^e z^(o−b)(2−(3/4)^b) − 7·2^e − 3^o.
```
The leading-term ratio is R_b=(2/3)^b(2−(3/4)^b)≤1. The same positive term is subtracted from numerator and denominator, so C/C_*≤R_b (strict when b>0). This formula for the maximal absolute carry is sharp at fixed feasible (o,e,b) by the word just given. The carry is odd as soon as e>0. Put M_start≡0 modulo that carry on the word's dyadic cylinder to attain it as an actual gcd, on either rail. The exceptional single odd step has gcd 1, consistent with the upper bound.

For the directional bound use just the first odd move in forward time. Its term has s_o=e−h−(o−1)=a−h, so
```
C_*−C ≥ 4·2^e z^(o−1) (1−2^(−(a−h))).
```
Since C_* is strictly below 8·2^e z^o, the quotient penalty exceeds (1−2^(−(a−h)))/3 when a−h>0. This gives the claim, including the equality-edge exclusion at fraction 5/6.

The statement about comparable-height returns is literal for fixed endpoint ratio bounds as lengths grow. In this full clock the bare multiplier is 3^o/2^e, and it is comparable to the height ratio with seed-dependent bounded factors along a nonrepeating orbit by the [summable signed table product](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md). Consequently e=o log₂3+O(1), so a=(log₂3−1)o+O(1). Finite comparable-endpoint examples of arbitrarily large o are also obtained by taking e nearest o log₂3 and choosing the initial CRT representative sufficiently high; for the fixed-count maximizing word they attain G=C_*, but the initial halving streak has exactly length a. The normalized-gcd certificate is therefore not vacuous in long named blocks, while the initial dip limits its role as an escape certificate.
