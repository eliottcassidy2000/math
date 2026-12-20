# Every odd base has a nonzero-sum carry tie, and attainable sums form a lattice

The [all-odd-period 8/24 constraint](https://github.com/eliottcassidy2000/math/blob/cf3e56cd851fde29b88b48b14e34190bbdaf3c4d/research/euler-pascal-all-odd-tied-sums-mod-24.md) restricts the possible centered sums without producing them in a given base. Here is a construction in **every odd integer base q≥3**, with tied odd length O(q) and signed sum q²−1. It works even for the bases excluded at both [period seven](https://github.com/eliottcassidy2000/math/blob/f990b1aac8b6c329e47de364c327e314c7ca23c5/research/euler-pascal-period-seven-ties-composite-4q-minus-1.md) and [period nine](https://github.com/eliottcassidy2000/math/blob/518ac57a7c5311759c38f242c3d4170ac944935d/research/pascal-period-nine-nonzero-ties-beyond-period-seven.md).

Define S_q as the attainable centered sums over all tied odd words. It is exactly a nonzero lattice g_q Z. In particular the universal divisibility is the *full* attainable-sum description in bases 3,5,7,9,11,13, with generators 8,24,8,8,24,8 respectively. This does not give the shortest period for a given sum.

## Build a diagonal inside the legal digit alphabet

Let J=K(0), U(t)=[[1,t],[0,1]], L(t)=[[1,0],[t,1]]. The words (x,0) and (0,x) realize U(2x) and L(2x/q), respectively, up to the scalar q. The centered contribution in either case is x. Every integer x can be split into summands of magnitude ≤h=(q−1)/2, taking at most ceil(|x|/h) such words, so no illegal digit or rational alphabet is needed.

Choose s=q if q≡1 (mod 4) and s=−q otherwise. Put a=2q, b=(s−1)/(2q), so 1+ab=s. Exact Gaussian elimination gives

    D = U(a) L(b) U(−a/s) L(−bs) = diag(s,s⁻¹).

The corresponding four shear words have centered totals
`q, (s−1)/4, −q/s, −s(s−1)/4`, all integers. Inverting by reversing the shear order and negating each parameter reverses the total **exactly**. The scalar q per two-digit block is irrelevant to the trace-zero read.

Conjugation by D takes U(2) to U(2q²). Hence D U(2) D⁻¹ U(−2q²) is the identity, yet the copy of its legal digit word has centered total 1−q². Appending J makes the word odd, its trace zero, and its total unchanged. Negate all centered digits to obtain q²−1 instead: the odd cyclic matching formula makes the trace change sign. Since the total magnitudes of the four shear parameters in their digit units are O(q²), splitting both diagonal words and the large U term costs O(q) digits. For example, with maximal constant-sign chunks the base-three and base-five certificates have lengths 53 and 61. The shorter word D J is already tied and has sum

    S_D = q(1−1/s) − (s−1)²/4.

The 8/24 constraints are automatically consistent with these signed sums. This exhibits a relation invisible in the matrix alone but nonzero in its marked digit sum; it uses the [atlas's common-frame clock comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), not a match between unrelated periods.

## Why a lattice, not just a semigroup

A trace-zero word W has transfer A with A²=−det(A) I. Therefore two copies of W prepend a scalar to any other tied word, without changing its trace-zero status or odd length. If a,b belong to S_q, then 2a+b belongs too. Also 0 belongs (J alone), and negating all centered digits gives −S_q=S_q. Let g=gcd(S_q), positive by the universal construction. Finite integer combinations of members give g, so repeated prepending and symmetry give **every element of 2g Z** in S_q. At least one member is an odd multiple of g, else the gcd would be at least 2g; translation by 2g Z then gives the other coset. Thus S_q=g Z. This also gives a constructive signed sum recipe once witnesses with gcd g are known.

For q=3,5 use q²−1=8,24. For q=7,9,11 use S_D=−8,−8,−24. For q=13, S_D=−24 and the period-seven factor pair −3,17 gives a witness of sum 16, forcing gcd 8. In general the bounds now read d_q | g_q | gcd(q²−1,S_D), where d_q=24 for q≡2 mod3 and 8 otherwise (additional witnesses refine the upper divisor). For example these two constructions alone leave choices 24 and 48 in base 17. Exact g_q in all bases remains open here.

The algebra is an odd carry-clock construction, not a statement about consecutive primes or a general-purpose algorithmic claim.
