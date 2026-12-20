# Two affine period-nine rails and exact tie-sum lattices

The [length-nine marked divisor equation](https://github.com/eliottcassidy2000/math/blob/518ac57a7c5311759c38f242c3d4170ac944935d/research/pascal-period-nine-nonzero-ties-beyond-period-seven.md) has two simple affine families. Unlike the [square dilation of the ternary tie](https://github.com/eliottcassidy2000/math/blob/f41af47fdcc383e33b4b6baada3b93e6036ffbbe/research/euler-pascal-base-three-two-ties-deformation.md), these are progressions in the base, not only square multiples. They give infinitely many odd bases with a nine-letter tie, and exact full sum lattices on several subprogressions.

| Base | Four unchanged centered digits (b,c,d,e) | Sum of the nine-word |
| --- | --- | --- |
| q=70j+11, j≥1 | (−2,−16j−5,1,−15j−5) | 8j |
| q=110j+53, j≥0 | (1,−2j−1,−2,44j+21) | 8(19j+9) |

In both rows the actual nine-word is (h,0,h,0,1,b,c,d,e), where h=(q−1)/2. The four remaining digits stay in [−h,h] along the entire rail. Their individual positions, not just their sum, enforce the matrix identity.

In the first rail the full attainable sum lattice is `8 gcd(j,3) Z` for odd j with 5∤j, and for even j satisfying q≡3 mod8 or q≡1 mod3. In the second it is `8 gcd(j,3) Z` for every even j. This is an all-period claim about sums, not a claim all multiples fit in nine letters.

## Construction: keep two slots fixed and solve the other two

In the length-nine equation put A=4b+1, D=A+4Bd and retain b,d and B. The remaining slots are forced as affine functions of q:

    e = (Bq−b)/A,
    c = −((AB+D)q+d)/(AD).

Indeed these give 4be+b+e=qB and
`(4Bc+4e+1)D=1−4qB²`. The first rail takes (B,b,d)=(3,−2,1), so (A,D)=(−7,5). Integrality requires q≡11 mod35, and the odd branch gives q≡11 mod70. The second takes (2,1,−2), so (A,D)=(5,−11), and odd integrality gives q≡53 mod110. The two initial zero contractions merge h+h+1=q and supply the scalar q². This argument uses the [marked divisor clock](https://github.com/eliottcassidy2000/math/blob/020dcabbc1ec278a8722ebf1c97ee6c49008bfe0/research/first-42-divisor-clock-fibonacci-full-period.md) in the sense of preserving the local labels until the denominator conditions have been checked.

Neither rail forces 4q−1 to be composite: its affine forms q and 4q−1 have constant terms coprime to the progression modulus, and two exclusions at odd primes outside the modulus cannot cover that prime (at 2 they are odd). Examples on the first rail with q and 4q−1 both prime are q=431,1061,1481; on the second q=53,383,2693. In these cases nine is the shortest nonzero-sum odd period by the [seven-letter obstruction](https://github.com/eliottcassidy2000/math/blob/f990b1aac8b6c329e47de364c327e314c7ca23c5/research/euler-pascal-period-seven-ties-composite-4q-minus-1.md) and the exclusion at lengths below seven. Infinitely many paired primes on either rail would follow from the simultaneous-prime conjecture, and is not asserted unconditionally.

## Exact lattice generator on the stated subsets

Write g for the generator. By the [lattice and shear law](https://github.com/eliottcassidy2000/math/blob/2f03402823823f530dee88572774a69f4c319642/research/pascal-odd-tie-universal-construction-and-sum-lattice.md), it divides q²−1, the rail sum, and
`S_D=q(1−1/s)−(s−1)²/4` for s=±q chosen congruent to 1 mod4. The [all-period congruence](https://github.com/eliottcassidy2000/math/blob/cf3e56cd851fde29b88b48b14e34190bbdaf3c4d/research/euler-pascal-all-odd-tied-sums-mod-24.md) says 8 always divides g, and 24 does when q≡2 mod3. On both rails the latter condition is exactly 3|j.

- First rail: every odd factor of g divides both j and q²−1, hence divides 120=11²−1, whose odd part is 15. If 5∤j that factor is absent; for j even s=−q and S_D=−(q+1)(q−3)/4 removes 5 since q≡1 mod5. The 2-part is exactly 8 for j odd by the rail sum, and for q≡3 mod8 by q²−1. For q≡7 mod8 a different witness is needed.
- First rail, the needed 2-part correction: if j is even and q≡7 mod8 and 3 divides 4q−1, the period-seven sum 4(q−1)/3 has exactly three factors of two. Otherwise this argument leaves the 2-part open.
- Second rail: any odd divisor of g divides 19j+9. Since 19q=110(19j+9)+17, it also divides 17²−19²=−72; thus the odd part divides 9. If 9∤j, the rail sum excludes a factor 9. If j even and 9|j, then s=q and S_D=(q−1)(5−q)/4 has valuation exactly one at 3 because q≡−1 mod9. For j even the 2-adic exponent is three from the rail sum. For j odd, the cases when the 2-part cannot be sharpened from the two universal witnesses are left open. Thus the unconditional exact second-rail claim established here is for all **even j**.

The conditional period statement and the unconditional rail identities do not depend on these stronger lattice comparisons, and none concerns the distribution of consecutive primes.
