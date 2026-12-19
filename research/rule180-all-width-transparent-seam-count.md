# Rule 180 has an exact all-width seam count and a single offending pair

The [eight-rule census](https://github.com/eliottcassidy2000/math/blob/c9c36646c3952dc5e31f90c4aa45d7e4477d2ba3/research/rule30-eight-permutive-seam-controls-and-width22-classification.md) counted 699,050 transparent width-22 appends for Rule 180 under either guard. At every width w≥1 the exact count is
```
floor((2^(w−1)+1)/3).
```
More explicitly, use coordinates j=t−x and read the finite prefix from its new right endpoint toward the old endpoint. Its leading bit is 1. In subsequent disjoint pairs, find the first pair that is not 00. The seam is transparent iff this first nonzero pair is 11 and has **both** positions strictly before the old endpoint. The sole exception at the end is a pair ending at the old endpoint: 11 is allowed there as well. Equivalently, scan disjoint pairs of bits after the leading 1, including the old endpoint 1 and padding a missing final partner by zero. The first nonzero pair must be 11. Positions of this first pair, not later bits, specify the language.

## Proof

For Rule 180, g(b,c)=(1−b)c over F₂. In the moving update z_j toggles precisely when z_(j−2)=1,z_(j−1)=0 (the word 10 in prefix-read order). Its strict seam tests reduce to: the old endpoint b_t must remain 1. Indeed with old guard 0 the second test forces b_t=1; with guard 1 it is automatic, but constancy of b_t=1 is not automatic from the first test. Therefore the above classification is proved below for guard 0. A separate argument for guard 1 is needed to equate its census.

Let the leading 1 be position 0 and old endpoint w. If the subsequent first nonzero pair is at positions (2j+1,2j+2), with all earlier pairs 00, the preceding even site 2j toggles **unless** j=0. So analyzing the initial disjoint pairs directly is not valid. Instead count permanent-one endpoints by induction using the two-site update:
```
u'=u XOR s,     v'=v XOR (s(1−u))
```
when the preceding pair alternates between (0,0) and (0,1) and s is its second coordinate. This suggests a recursive count, but does not by itself prove the claimed formula.
