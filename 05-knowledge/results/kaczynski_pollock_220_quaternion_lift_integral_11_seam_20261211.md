# An exact quaternion lift on the 11-adic Pollock net

2026-12-11. Joins [Euler's rational projective Klein four](https://app.slack.com/archives/C0CR5PHT4LR/p1797001209874779), the [pentagon residue reader](https://app.slack.com/archives/C0CR5PHT4LR/p1797001031320479), and the [rational norm automorphism calculation](kaczynski_pollock_220_conic_full_asymptotic_no_sector_20261211.md). The square-root multipliers that fail over Q exist at 11, but they complete a quaternion, not a Klein-four group.

Let Q be the binary quartic of the 220 conic and let T1,T2,T3 be the three integral matrices in the preceding note, with squares κI for κ=−135,54,10. Since all three κ are nonsquares mod 11 and −1 is a nonsquare, choose a unit λ_i in Z_11 with λ_i²=−1/κ_i, using Hensel on the two roots mod 11. Then U_i=λ_i T_i preserves Q, and U_i²=−I. The first two anticommute and generate Q8: their product has the third projective direction and also squares to −I. For every k≥1 the entire linear automorphism group of Q over Z/11^k Z is exactly this reduction of Q8. In contrast over Q only ±I preserve the exact value.

## No extra symmetry at finite depth

Over F_11 there are precisely eight projective root symmetries. In the normal form that makes a matrix's first nonzero entry 1, the following lists them and their multipliers:
```
matrix entries rowwise   Q(Mv)/Q(v)
 0,1,4,6                  6
 0,1,7,0                  5
 1,0,0,1                  1
 1,0,6,10                10
 1,7,0,10                10
 1,7,6,10                 1
 1,9,3,0                  8
 1,9,3,10                 3
```
This is an exact finite check by comparing Q(M(t,1)) and k Q(t,1) at t=0,1,2,3,4 (fix k using t=1). A scalar correction exists iff the multiplier is a fourth power, equivalently a square at 11; exactly the Klein subgroup of four rows qualifies. There are two scalar choices per qualified row, agreeing with the indicated Q8. Thus the extra harmonic projective symmetry of the reduced roots does not yield extra norm isometries.

All four projective roots are simple and rational at 11, namely 0,2,4,∞ in y/z. They lift to four disjoint projective roots over every Z/11^k Z. A matrix reducing to the identity and preserving Q fixes each lifted root, by uniqueness of the lift. Three distinct roots with pairwise unit cross determinant already force a projective matrix to be scalar (send them to 0,1,∞). A scalar congruent to 1 mod 11 with fourth power one is 1 mod 11^k. Thus no new automorphism enters in the kernel of reduction, and the eight listed compatible lifts exhaust each depth.

## The integral parity read

Before division by the common denominator of the conic vector, evaluate its five slots on each of the four root directions. Reading successive multiplication by 3 on their nonzero mod-11 ratios, and starting the label clock at 0, gives
```
direction y/z   ordered labels   parity
 0               0,1,4,2,3       even
 2               0,1,3,2,4       odd
 4               0,2,4,1,3       odd
 infinity        0,2,3,1,4       even.
```
The common scale does not affect the ratios. The Klein quotient acts regularly on these four directions. T1 sends 0 to 4 and T2 sends 0 to 2; each changes parity everywhere (the remaining direction pairs have the opposite parity as well). T3 sends 0 to infinity and preserves parity. Thus the pentagon orientation bit on this conic is a genuine nontrivial character of the quaternion lift, trivial on its central sign and changing on two of the three projective involutions. This concerns the full 11-adic parameter space. It does not claim that the chosen global progression is invariant under the nonrational lifts.
