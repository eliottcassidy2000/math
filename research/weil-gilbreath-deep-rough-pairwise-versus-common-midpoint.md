# A three-survivor obstruction missed by every pair

**Proved at the shared-midpoint residue layer; exact consecutive-prime fixture.** This follows the [ternary and shared-midpoint congruences](https://github.com/eliottcassidy2000/math/blob/3e696de5fa413c932b8668b76c384a33a38943c2/research/erdos-gilbreath-deep-rough-four-congruence-adjacency-gate.md) and the [mod-32 histogram bound](https://github.com/eliottcassidy2000/math/blob/9edbd9cea9b47b378437f40844e5ddcad599831f/research/weil-gilbreath-deep-rough-common-midpoint-dyadic-gates.md). Keep the same short band in which all rough composites must have one integer midpoint A.

At any odd sieve prime ℓ, a rough composite n=A²−b² is nonzero mod ℓ. Thus all rough composites must simultaneously lie in one of the sets (u−QR₀) without zero, where u ranges over the squares modulo ℓ and QR₀ includes 0. This is stronger than independently choosing a square u for each pair. Modulo 7 the complete catalogue is
```
A²   possible nonzero n
 0   3 5 6
 1   1 4 6
 2   1 2 5
 4   2 3 4
```
Residues 3,4,6 pass every pair test: 3/4 can use A²=4, 3/6 can use 0, and 4/6 can use 1. No one midpoint square supports the triple. For comparison, mod 5 the available pairs are {1,4}, {1,2}, {3,4}, forming a path; it has no three-distinct-residue pairwise false positive. This typed distinction is the same *kind* of common-witness obstruction as the archived [nested Petersen seams](https://github.com/eliottcassidy2000/math/blob/dd87db78d7ba8ff41231a2ac905778ed38ea6c4c/research/petersen-divisor-nested-seams-and-gilbreath-half-wheel.md), but the present sets are literal quadratic residue translates, not graph cuts.

A finite fixture survives the entire mod 3, mod 5, mod 32 common-midpoint obscuration, and all pairwise mod-7 tests. Take Q=1187, H=34; in the interval with prime endpoints 1,488,239 and 1,488,343 the only sieve survivors strictly between them are:
```
n            mod 3   mod 5   mod 7   mod 32
1,488,241       1       1       6       17
1,488,301       1       1       3       13
1,488,337       1       2       4       17
```
At 3 use A²=1; at 5 use A²=1; at 32 use A²=17 (radius squares 0 or 4). All can be combined with any successful mod-7 pair witness by CRT on A. But no mod-7 choice works on the whole set. Thus this unmarked residue bank forces at least one prime without identifying which; trial division verifies all three are prime. The band requirements follow from 34²<1187, span 104, and the endpoints lying in (1187²,1187²+2·1187·34]. Exact sweep for odd Q≤1500 at H=floor(√(Q−1)) found this as the first such parameterized fixture with three rough interiors, prime endpoints, and a common compatible midpoint residue at 3, 5, and 32 using the stated residue-bank tests (not enforcing every other modulus or the integer midpoint's known possible range). Tested 34 candidates satisfying those common-residue prefilters through the first witness. No claim about an undilated all-chamber theorem or a bound away from the deep sieve follows.

In contrast to the [actual shared-prime switch](https://github.com/eliottcassidy2000/math/blob/2e786eccab3b57c63dcdfd7bea6fed35c61d8aa8/research/gilbreath-shared-actual-prime-shortest-two-tape-switch.md), this rejects a proposed adjacency by a joint residue read, not by assuming the missing prime is already marked. Fixed-depth sieve tests still need height control to speak to the anchored Gilbreath wall.
