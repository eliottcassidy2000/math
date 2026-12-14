# Exact finite census on the 16-slot elementary clock

Extend [the 4- and 8-slot elementary census](https://github.com/eliottcassidy2000/math/blob/1a6de3316930fae477000e5c8a0077779e30f51a/research/rule90_elementary_four_eight_clock_exact_finite_census.md) by using the generator-difference basis. Write G=(C₂)^d with D=2^d, generators g_i, t_i=g_i−1, and t_S=product of t_i over S. This is an integral basis, with t_i²=−2t_i. The elementary comparison is U²=aug(U); the zero-augmentation scalar is zero modulo 2^r (an even idempotent). Write C_r for the number of primitive, zero-augmentation solutions at precision r; primitive means nonzero modulo 2. For d=4,
```
C_1=2^15−1,   C_2=1151·2^15,    C_3=2^34,
C_4=1152·2^30,   C_5=30·2^44,    C_r=0 for r≥6.
```
Consequently the **full zero-augmentation branch**, including divisible inputs, is
```
r=1:                2^15
r=2:                1152·2^15
r=3:                17·2^30
even r≥4:           2304·2^(15r/2)
odd r≥5:            2^20·2^(15(r−1)/2).
```
The full Frobenius count adds the unit branch, 2^15 at r=1 and 16·2^15 at every r≥2. The exact zero seed stop is 6 digits, consistent with the [sharp all-rank elementary theorem](https://github.com/eliottcassidy2000/math/blob/936b0734d1b037c3638b8d9b80e55d0313016e48/research/hardy_rule90_elementary_binary_clock_sharp_zero_stop_20261214.md).

## First two digits as an exterior equations filter

Normalize the constant coefficient in the t-basis to zero for the zero branch. For a binary seed A, the diagonal square terms force its degree-one coefficients to vanish modulo 4. For remaining terms, the test is that the sum of unordered products of disjoint occupied subsets vanish in the squarefree exterior algebra in characteristic two. In degree four this is exactly the vector of Pfaffians of the quadratic part q=A_2: all vanish iff q has alternating rank at most two. In d=4 this gives 1+35=36 quadratic choices (nonzero decomposable bivectors are in bijection with 2-planes). There are 2^5 unrestricted cubic/top coefficients. Each of the resulting 1152 seeds has 2^15 lifts mod 4: changing A by 2B does not change A² mod 4. Remove the zero seed for C_2. In the unit branch write U=1+W and aug(W)=0; modulo 4 the linear coefficients in W are free and every coefficient of higher degree is forced by its strictly lower-degree coefficients in 2W+W². The monomials realize all 2^d choices. If U=g+V with V even and augmentation zero, factor U²−1=2gV(1+gV/2). The last factor is a unit (augmentation 1), so the exact unit count is D·2^(D−1) for every r≥2.

## Exact third through sixth digits, d=4

Write U=A+2B+4C+8E+16F+…, binary coefficient vectors in t_S, constant zero. Then:

* Mod 8 the degree-two component of A² is 4A_2, and no other degree-two contribution can cancel it. Hence A starts in degree three. All such seeds square to zero on their own modulo 8 in dimension four. The remaining condition is A_3 B_1=0 as a degree-four exterior pairing. If A_3≠0 there are 30 seeds, each with 2^14 choices of B and 2^15 of C. If only A_4 is nonzero there is one seed with 2^15 choices of both. This gives C_3.
* Mod 16 the degree-one obstruction −8B_1 forces B_1=0. Then the degree-three term −8A_3 has no cancellation, so the only primitive A is the top monomial t_{1234}. Now the only possible obstruction is eight times the Pfaffian of B_2 at degree four. Thus B has 36 quadratic possibilities and 2^5 higher choices, while C,E are free. This gives C_4.
* Mod 32, with A=t_{1234}, the degree-two term 16B_2 forces B_2=0. Then all remaining defect is at the top degree, namely 16 times the parity
```
    1 + Σ_i C_{ {i} } (1 + B_{ [4] minus {i} }).
```
Here A² gives 1, 8AC gives the singleton sum, and 16BC gives the complementary pairing. Hence the four cubic coordinates of B cannot all be 1 (15 possibilities); its top coefficient is free. The affine condition on C gives 2^14 choices, and E,F are free. This gives C_5.
* Mod 64 the degree-one term is −32C_1, so C_1=0, contradicting the previous affine condition. This proves C_6=0 outright.

Factor out the exact common 2-adic valuation as in the [earlier census](https://github.com/eliottcassidy2000/math/blob/1a6de3316930fae477000e5c8a0077779e30f51a/research/rule90_elementary_four_eight_clock_exact_finite_census.md): the zero count at r is 2^(15 floor(r/2)) plus Σ C_e·2^(15(r−e)/2) over 1≤e≤r with e≡r mod2. This gives the stated formulas.

## Bigger elementary clocks at the first two gates

The same mod-4 equations give 5,144,576 zero-augmentation seeds at d=5 and 91,673,929,449,472 at d=6 (each count includes zero, and each seed lifts in 2^(D−1) ways mod 4). At d=5, if q=0 there are 2^16 higher choices; each of the 155 nonzero decomposable q leaves one linear condition q A_3=0 and 2^15 choices. At d=6 there are 651 nonzero decomposable q. For each such q, q A_3=0 has rank four (use q as the exterior product of the first two coordinates), leaving 16 cubic coordinates; in degree six the map A_4↦q A_4 is onto the top line and hence leaves 14 choices of coordinates (2^14 ways) after allowing the divided square of A_3. Degrees five and six are free, giving 2^37 higher choices per nonzero q. For q=0 the degree-six equation on the 20 cubic coordinates pairs the 10 complementary triples, a split quadratic form with 2^19+2^9 zeros; degrees four to six then contribute 2^22.

The next gate at d=5 counts primitive mod-8 lifts exactly too. A_2=0 is necessary as before. Two triples can now meet once and make a degree-five term in A²/4, but it is canceled by A_3 B_2 when A_3≠0, because the complementary top pairing is onto. The degree-four map B_1↦A_3 B_1 has rank 2 or 4, the rank of the dual alternating 2-form of A_3. There are 155 nonzero cubic forms of the first kind and 868 of the second. The top image adds one further rank, regardless of A_4. For A_3=0,A_4≠0 the rank is one, and for just the top seed the rank is zero. Thus the primitive mod-8 count is
```
  (155·2^6)·2^(62−3) + (868·2^6)·2^(62−5)
    + 62·2^(62−1) + 2^62.
```
This is finite group-ring arithmetic; the Pfaffian enters because the first gate detects the exterior quadratic part rather than ordinary Frobenius squaring in characteristic two. No conclusion about prime-wall marks or descent is implied.
