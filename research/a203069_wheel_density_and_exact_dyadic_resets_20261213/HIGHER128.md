# The first 64-row gap and an unrestricted 944–960 bracket at 128 rows

**Theorem.** The 64-point error spectrum has no values 226, 228 or 230. At 128 points the unrestricted minimum lies in 944–960. The upper value is the three-bit quotient. No restriction on the degree of any row map is imposed. The arguments use [the exact 64-row minimum and 32-row gap](https://github.com/eliottcassidy2000/math/blob/3898b6f47885986a2c1e98fbb0c2fdb3612c9b90/research/littlewood_additive_seam_exact_64_by_anchored_groups_20261213.md), [Hadamard's join bound](https://github.com/eliottcassidy2000/math/blob/94ea61d69056a21195ae0c7bdd45b4941b417a42/research/additive_seam_rigid_hyperplane_cross_cost.md), and [the divisible-code residual technique](https://github.com/eliottcassidy2000/translations/commit/47e722fe931c94fc66ec16410135d0bf0782183d).

## 64 rows with an optimal half

If one 32-half is optimal and the whole count is below 232, the other half must also be optimal: a nonoptimal half costs at least 56 and the join costs at least 128. Use the join notation b+δ_a+f from [the equality classification](EQUALITY64.md). Each of the eight labels has four rows. For each label let d_a be its minimum affine distance. The pair lower bounds give sum d_a≥32. All d_a have the same parity because the indicators δ_a have even weight and all affine words have even weight. Thus the sum is even. The actual cross cost is at most 134 (the full count is even and below 232), so 4 sum d_a≤134 forces sum d_a=32. Equality in all pair bounds gives d_a=4 for each a.

A different affine correction for a row then costs at least 16−4=12, because distinct affine words differ in at least 16 positions. If any row took such a correction, the crossing cost would increase by at least eight. That contradicts the assumed cost at most 134. Thus an optimum half and total below 232 force the exact count 224.

## 64 rows without an optimal half

Then all 32-halves cost at least 56. Each bad pair belongs to 31 halves and there are 126, giving an even lower bound of 228. For completeness the general divisibility transfer is below.

On q binary addresses let each affine half cost at least L. For nonzero normal n let b(n)=2L+2E_n be the sum of the two opposite half counts. Evenness of affine flat counts gives E_n a nonnegative integer. Write B for total errors and S=sum E_n. Incidence counting gives
`S=((q/2−1)B−2(q−1)L)/2`.
For direction d≠0 let W(d)=sum_(n·d=1) E_n. Inverting the Walsh transform of the direction histogram gives
`m_d = B−4L−(8/q) W(d)`.
Indeed the Walsh transform at normal n is 2b(n)−B and at zero is B. Direction parity m_d mod 2 is linear in d, because the q/2 pairs in a direction read each row covector exactly once and q/2 is even. Thus the nonzero columns n repeated E_n times, supplemented if necessary by q/8 copies of the parity functional, give a q/4-divisible binary evaluation code without any zero coordinate columns. Its length is S or S+q/8. A full-length divisible code of length N always has a word of weight at least N/2, and deleting that word's support halves the divisibility on the remaining nonzero columns. This elementary test already suffices here; no classification is needed.

At q=64, L=56, the candidate 228 would require a 16-divisible code of length 6 or 14, impossible. The candidate 230 gives lengths 37 or 45. A word of maximum weight in length 37 has weight 32 and leaves five columns of divisibility eight. In length 45 it has weight 32, leaving 13 columns of divisibility eight; weight eight then leaves five at divisibility four, and weight four leaves one at divisibility two. Both are impossible. This proves the gap after 224.

## 128 rows

An optimal 64-half is necessarily the eight-fiber mask by the equality theorem. The join bound gives at least 512 cross errors. Both halves contribute at least 224, so the whole count is at least 960 in that case. Otherwise every 64-half costs at least 232 by the gap just proved. With q=128,L=232, simple incidence averaging gives an even floor of 936. The four successive candidates 936, 938, 940 and 942 give pairs of possible full-length 32-divisible lengths (20,36), (83,99), (146,162) and (209,225), respectively. None passes the recursive maximum-word test. The [short replay](higher-replay.js) branches over every maximum weight allowed by the mean and divisibility, so it certifies all eight exclusions independently of a code table. At 944 the length test no longer rules out both possibilities.

Thus 944–960 is presently established by this argument. Neither an optimum at 944 nor the existence of a 232-error 64-board is asserted.
