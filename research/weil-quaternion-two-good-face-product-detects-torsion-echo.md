# Two good tetrahedral ports detect the quaternion sum and its torsion echo

This answers the [named-product question](https://app.slack.com/archives/C0CR5PHT4LR/p1797539340510879) for the [full augmented invariant exterior complex](https://github.com/eliottcassidy2000/math/blob/2f9c209c84781d2cf09e76f81114fe0e4b47cc12/research/weil-dyadic-exterior-face-boundary-nonlifting-orbit-homology.md), not for a selected Latin sheet or a physical stress. It makes [the order-four torsion echo](https://github.com/eliottcassidy2000/abstract-structures/blob/11a9dbd700c56bea7948a9a62bebbe3b87a76ddd/concepts/marked-integral-lattice/dyadic-bad-face-cycle-reduction-torsion-echo.md) readable by a two-factor character of good-face coefficients, without reconstructing any of the three bad orbit bits.

Label Q8 by 0,…,7 for 1,i,i²,i³,j,ij,i²j,i³j, with j²=i² and jij⁻¹=i⁻¹. Orient representatives in increasing order and use signed orbit sums on good orbits. Denote the coefficient of a representative face by x_(label string), taken modulo 2^a. At a≥2 the two good orbits with representatives 0145 and 1245 give the phase
```
F_a(x)=exp(2πi x_1245 /2^a) · exp(−2πi x_0145 /2^a).
```
For any invariant cycle in cardinality four, the square of F_a is +1 on a zero bad quotient and −1 on the surviving nonzero quaternion combination. Thus its reality alone reads the sum. Furthermore, F_a itself is an exact order-four homology character and reads the nontrivial echo after the bad label dies on reduction.

## Named calculation and compatibility

Use the sum of boundary rows represented by 014, 024 and 034. Its good-column vector is zero except for −2 at 0145 and +2 at 1245. Its bad-column parity is zero except at 0246, one of the three cyclic subgroup tetrahedra. Thus on cycles, writing Δ=x_1245−x_0145,
```
2Δ + x_0246 = 0  (mod 2^a).
```
Here signs of bad orbits can be altered without effect since their coefficients are 0 or 2^(a−1). On the known survivor the three bad coefficients are equal and nonzero. The relation proves F_a²=−1 exactly there. When the bad quotient is zero, the same phase is +1 or −1; on integral good cycles the equation is 2Δ=0 over Z, so the persistent integral class gives +1.

The two good rows of the incoming boundary in degree five are **identical integrally**. In representative order with tetra masks in binary, the good representatives 51 and 54 (decimal masks) each have row (0,1,1,1,1,0,0) against the seven increasing degree-five orbit representatives. Hence Δ vanishes on every incoming boundary and defines a homology character. The cycle carrying the bad sum has F_a=±i, so this character is surjective onto the fourth roots of unity. Passing down one precision squares the phase (by coefficient reduction), so its first remnant has phase −1 and its next remnant has phase +1. This is also a two-coordinate implementation of the [divided boundary echo](https://github.com/eliottcassidy2000/math/blob/aa67c1ad2dbf590328513c446104aa3d710c7f3d/research/gauss-quaternion-dyadic-reduction-one-step-ghost.md), rather than three explicit boundary-row reads.

## Minimum among good-orbit product tests

A product test supported on a single good orbit coefficient is a root-of-unity character of that coordinate. Every good degree-four row of the incoming integral boundary has an entry ±1. Such a one-coordinate character can be trivial on all boundaries only if it is itself trivial. Thus the two-factor product is minimal among products of fixed good-orbit characters that descend to homology. This is not a lower bound if one permits arbitrary pooled queries as one report, or permits reading a bad coordinate directly: a single bad coordinate suffices for the quotient bit on a trusted cycle, but does not see the echo.

The named rows can be reproduced from the full exterior-face replay: when transporting a representative, use the sign of the permutation of its sorted names, and for deletion of the r-th name multiply by (−1)^r with zero-based r. In decimal masks the three outgoing boundary rows are 19, 21, 25. Their sum in degree four, at all orbit representatives in increasing mask order 15,23,27,29,30,51,53,54,58,85,90, is (0,0,0,0,0,−2,0,2,0,1,0) after choosing either sign of the 85 bad orbit. An all-positive sum rather than a signed representative can be used for the bad orbits provided the bad entries are reduced mod two before multiplying by the top digit. Changing orientations of named good representatives changes the corresponding exponent conventions but not the two-factor minimum.
