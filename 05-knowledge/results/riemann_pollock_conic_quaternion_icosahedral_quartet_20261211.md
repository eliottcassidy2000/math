# The conic's quaternion norm lift and its four tournament addresses

This is a marked refinement of the [220 conic](https://github.com/eliottcassidy2000/math/commit/93a3a30eccbde5bcee168a1394dafe933738dc84), [Euler's projective symmetries](https://app.slack.com/archives/C0CR5PHT4LR/p1797001209874779), and the [24-state triangle-reversal graph](https://github.com/eliottcassidy2000/math/blob/11648d15796a98ae1c3dcef4b0e9c0a06ddfe7c9/05-knowledge/results/riemann_pollock_regular_tournament_icosahedral_double_cover_20261211.md). There are two different symmetry questions: preserving four projective roots and preserving the quartic itself.

Let Q(y,z)=440y⁴−56y³z−1941y²z²−140yz³+2750z⁴. Denote the three matrices in Euler's post by A,B,C, in that order. For M=A,B,C, write κ=M²=−135,54,10 as a scalar. Direct substitution gives Q(Mx)=κ²Q(x). The exact products are AB=27C and BA=−27C; thus the matrices commute projectively but A and B anticommute linearly.

## The harmonic extra symmetries do not preserve the norm

Modulo 11, Q=−yz(y−2z)(y−4z), with simple roots ∞,0,2,4. For this ordering the cross-ratio (det(a,c)det(b,d))/(det(a,d)det(b,c)) is 2. Its six anharmonic values give three distinct elements {2,−1,1/2}; equivalently the projective stabilizer has size 8, since a projectivity is unique for three points and the permutations preserving the cross-ratio are exactly those realizable. A,B,C and the identity form its Klein four. The mirror (y,z)↦(4z−y,z) is not in the four (it fixes ∞ and 2) and sends Q to −Q. That entire extra coset has nonsquare multiplier because the original four have square multipliers and −1 is nonsquare. Multiplying the matrix by a scalar changes the multiplier by a fourth power, so no element of the extra coset can preserve Q.

All three κ are nonsquares mod 11 (8,10,10), and −κ is square. Consequently each nontrivial projective symmetry of the Klein four has exactly two linear norm-preserving lifts ±tM, where t²κ=−1; the two lifts of the identity are ±I. All six noncentral elements square to −I and the chosen lifts of A,B anticommute. The exact norm group over F_11 is therefore Q8, not a dihedral group.

There is a useful depth separation. The four projective roots modulo 121 in the same order are [1:77],[11:1],[101:1],[15:1]. The determinant cross-ratio is 101 mod 121. None of its five nonidentity anharmonic transforms fixes it: the exceptional harmonic values 2,−1,1/2 are excluded and lambda²−lambda+1 is nonzero already mod 11. Thus modulo 121, as over Z_11, the projective stabilizer is just the Klein four. Meanwhile the norm-preserving lifts of A,B,C exist over Z_11 by the simple-root Hensel lift of t²κ=−1. Conversely an exact norm symmetry over Z_11 is projectively in the Klein four by that cross-ratio test and, on each of its classes, can differ from a known lift only by a fourth root of 1, hence by ±1. So the norm group stays Q8 even though the harmonic projective enlargement dies in one digit.

## What the four roots read in the icosahedral double

Put x=6y²−15z² and L=24y−15z. The marked conic offsets, up to a common unit, are
(−9x,−5x+yL,−x−yL,7x+zL,8x−zL).
At the four parameter roots use the label order of the successive powers of 3, starting with the entry in slot 0. The exact table is:

| parameter | offset values mod 11 | clock | parity |
|---|---|---|---|
| ∞ | 1,5,3,9,4 | 02314 | even |
| 0 | 3,9,4,1,5 | 01423 | even |
| 2 | 7,10,2,8,6 | 01324 | odd |
| 4 | 8,7,2,10,6 | 02413 | odd |

The arc distances within each parity pair are 6 and all four cross-parity distances are 7, so the quartet contains no one-triangle move. Projectively A exchanges ∞↔2 and 0↔4; B exchanges ∞↔4 and 0↔2; C exchanges ∞↔0 and 2↔4. On the clocks these are precisely the slot relabelings (1 2), (3 4), and their product respectively (slot labels start at 0). This can be checked by applying the permutations to the words and rotating back to start at 0. Hence the same action is regular on the four parameter roots and on their four labeled tournament addresses. The slot stabilizer of the quartet has size exactly four: any stabilizer of a single clock would be contained in its C5 rotation subgroup, whose nonidentity elements cannot move just the other three states. Nor can they fix every clock: the two even clocks at distance 6 generate distinct C5 subgroups, since powers of a fixed clock have distances only 0,5,10. This gives the upper bound four, matching the displayed permutations.

The projective Klein four is a slot-relabeling symmetry of the marked quartet. Its central extension Q8 lives on linear conic parameters, and ±I cannot be distinguished from the projective offsets (the conic map is quadratic). The fixed progression selects one root, not all four at once, and nothing here asserts that the extra mod-11 mirror persists as an integral witness or gives across-prime Frobenius gluing.

## Replay

Enumerating all 13,200 invertible 2×2 matrices over F_11 gives eight exact norm symmetries, with element-order counts 1,1,6 at orders 1,2,4. To test quartic equality, evaluate on all 12 directions of P¹(F_11): a homogeneous degree-four difference vanishing there is identically zero. The four simple roots modulo 121 were independently checked by substitution in the primitive charts. The six arc distances follow by comparing, for each pair of slots, whether the forward difference in clock position is 1 or 2.
