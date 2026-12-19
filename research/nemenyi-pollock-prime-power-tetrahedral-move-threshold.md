# Prime powers: exactly when all three positive Pollock moves open

In the [marked positive tetrahedral frame](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/research/pollock-markov-tetrahedron-prime-centers-matching-composite-branching.md), fix the fifth index and the mean m of the four remaining shifted tetrahedral indices. The first exponent k for a center m=p^k to admit three **distinct positive integral** Vieta neighbors, modulo permutations of the companions, is 5 for p=2, 4 for p=3, 3 for p=5, and 2 for every p≥7.

## Proof and witnesses

The companion indices are m+(A+B+C)/2, m+(A−B−C)/2, m+(−A+B−C)/2, m+(−A−B+C)/2. They are positive integers precisely when A+B+C is even and the least of the four signed sums is at least 2−2m. The involution C↦−C−AB/m leaves m(A²+B²+C²)+ABC and thus their tetrahedral total unchanged; the other two moves are cyclic. The new packet is integral iff 2m divides AB, and positivity must be checked again. Permutations and even sign changes of (A,B,C) are actual tetrahedral symmetries; the sorted absolute values and sign of the product form a complete invariant, including zeros.

For m=p², p≥7, use (6p,4p,−2p). The initial absolute sum is 12p≤2m−2. The changed coordinates in the three individual moves are 8−6p, 12−4p, 2p−24; their absolute values all decrease, and they fall respectively above 4p, between 2p and 4p, and below 2p. The three unordered outputs are distinct. All pair products are divisible by 2m. The same construction with integer parameter 9 gives m=81 and frame (54,36,−18). For m=32 use (24,16,−8), whose respective changed coordinates are −20,−10,−4. For m=125 use (100,50,−40), with changed coordinates −84,−18,0. Each satisfies the same divisibility, positivity, and distinctness checks. Multiplying both m and all coordinates by a positive integer scales all the companions and commutes with the move, so these witnesses work at every higher exponent for their prime.

All odd prime centers are excluded by the archived matching theorem. The remaining subthreshold centers have the following exact finite maximum degrees:

| m | 2 | 4 | 8 | 16 | 9 | 27 | 25 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Max degree | 0 | 0 | 1 | 2 | 1 | 2 | 2 |

Replay: enumerate 0≤B≤A≤2m−2 and −B≤C≤B; permutations and even sign changes put every frame in this range, and complementary pairs of positive indices give |A|,|B|,|C|≤2m−2. Test the four positivity inequalities and even sum. For each of the three candidate moves test 2m divisibility and the new positivity inequalities, then count distinct sorted-magnitude/product-sign marks other than the original. This exact finite enumeration proves the exclusions.

## What this does not prove

The result isolates when the solid symmetry supplies three distinct local moves on positive integers. The archived no-cubic-subgraph theorem prevents them from closing into a finite cubic positive-packet graph. More importantly, each move preserves the target and therefore cannot manufacture a packet for an unrepresented target. Scaling the witnesses changes the target. Neither maneuver proves the five-tetrahedral conjecture or says anything about the number of Fermat primes. For comparison [Brady's seven-octahedral result](https://arxiv.org/abs/1509.04316) handles every integer above exp(10^7) by a separate method.
