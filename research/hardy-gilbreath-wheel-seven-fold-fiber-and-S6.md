# A seven-block wheel fiber is not the outer involution of S6

The archived [wheel-front calculation](https://github.com/eliottcassidy2000/math/blob/232ea7813ece4c25ebaccac1d43f5c95b3f855eb/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-WHEEL-FRONTS.md)
has a six-hole, zero-payment extension beginning at 18,540,463.
Replaying it gives these eight consecutive primes:
```
18540463 18540479 18540481 18540491 18540493 18540497 18540499 18540503
```
The new half-gap is 8. The omitted odd 3-wheel sites relative to the
left endpoint are 4,6,10,12,22,24, with respective divisor witnesses
11,101,7,5,5,7. Four omissions belong to the added interval and two
are inside the old block. The full half-gap word is (8,1,5,1,2,1,2).
Its two depth-five values are (0,3), so its survivor pays zero at
depth six.

## The ambiguity begins before the final survivor

The first absolute-difference row is (7,4,4,1,1,1). Among consecutive
eight-prime windows with last prime <=22,000,000, exactly seven have
that first row in the same orientation. Thus all seven have *every*
later row identical, including the same (0,3) pair and zero-payment
survivor. Nonetheless their wheel-hole counts and spans differ.

| First prime | Half-gaps | Holes | Ordinary span |
|---:|:---|---:|---:|
| 3,748,841 | 3,10,6,2,3,4,3 | 14 | 62 |
| 6,739,709 | 7,14,10,6,5,4,3 | 26 | 98 |
| 9,334,421 | 3,10,6,2,3,4,5 | 15 | 66 |
| 13,083,937 | 17,10,6,2,3,4,5 | 24 | 94 |
| 13,896,341 | 1,8,4,8,7,6,5 | 19 | 78 |
| 17,106,049 | 14,7,11,7,6,5,4 | 29 | 108 |
| 18,540,463 | 8,1,5,1,2,1,2 | 6 | 40 |

The span distinguishes these seven witnesses by itself. If the reads
must be individual half-gap coordinates chosen in advance, no one
suffices; the unique successful pair is (first,last). Both claims are
finite, not reconstruction guarantees for unrestricted prime windows.
For replay, sieve through 22,000,000 inclusive; slide over consecutive
eight-prime windows starting above 3. Keep a window iff its vector of
absolute adjacent half-gap differences agrees exactly. Count integers
of the starting parity not divisible by 3 in the closed span, and
subtract eight. Comparing all seven single columns and all 21 column
pairs verifies the probe result.

## Compare with the actual symmetric-group tower

For n>=3, n≠6, the canonical inner map identifies S_n with Aut(S_n).
For n=2 it is the trivial map from C2 to the trivial group. At n=6
it is instead a proper injection, of index two: the outer class
exchanges ordinary transpositions and triple transpositions, each
a class of size 15. Equivalently it exchanges the two inequivalent
faithful actions of the abstract group on six points. Every faithful
six-point action is an isomorphism to the full permutation group on
those points, and equivalence of such actions is exactly inner
conjugacy. So Out(S6)=C2 gives two actions, not a many-to-one map.
See [Wilson, §2.4](https://cjhb.site/Files.php/Books/Book%20Series/GTM/251%20The%20Finite%20Simple%20Groups%20by%20Robert%20A.%20Wilson.pdf#page=34).

The next tower stage is stationary: Aut(S6)=Aut(A6) via restriction
(injective because the centralizer of A6 is trivial, and the groups
both have order 1440). A6 is the derived group of Aut(A6), since
A6 is perfect and Out(A6) has order four and is abelian. Any
automorphism of Aut(A6) thus restricts to A6, and subtracting the
corresponding inner conjugation gives one fixing A6 pointwise. Such
an automorphism is trivial because the centralizer of A6 in Aut(A6)
is trivial. The tower is 720 → 1440 → 1440, not 6 → 2.
In the reverse direction [Robinson, Theorem 7](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/76CDB47282769F7D5BC23459F0539CAB/S0013091500016709a.pdf/groups_with_prescribed_automorphism_group.pdf)
proves that S6 is not the full automorphism group of any group.

Thus the appropriate comparison is between *which marks are retained*.
S6 has two reversible descriptions of a faithful action; the wheel
read has seven genuinely different witnessed inputs already after one
irreversible fold. The outer involution cannot account for a fiber of
seven as one orbit. The wheel data also do not prove a relationship
between prime gaps and the existence of nonstationary automorphism towers.
