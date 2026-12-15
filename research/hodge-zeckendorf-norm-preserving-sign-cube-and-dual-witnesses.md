# Norm-preserving sign cubes: split test lines and Zeckendorf–Ferrers marks

The [split test line](https://github.com/eliottcassidy2000/math/blob/6674c84c4755d4d10b42a69d128f5bc8fa1a793e/research/eight-plane-det-cover-complete-saturation-by-splitting-test-line.md) sees the three positive coordinate sheets with pattern −,+,+, despite agreement of the norms along the line. One can act on **each of the three sheet labels independently**. This gives an integral dual to the three positive coordinate classes, not just a witness that their sum is not divisible by three. The archived [golden-norm Ferrers rails](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) furnish a separate, literal sign cube from evaluating named digits at the two roots of the Fibonacci recurrence. The two towers are not identified.

## Geometric cube of test classes

Keep the conic over the general test line and the twelve X-zeros in distinct free orbits of the Klein four sign group. For a chosen subset of the three nontrivial involutions, allocate one distinct free orbit to each. In that orbit move its chosen X-zero a to g(a) in the Y restriction, for the allocated involution g. Work with a coordinate in which g acts by z↦−z. The rational multiplier for that move is (z+a)/(z−a). Its full norm is one. Its restriction to the fixed-point pair of g has product −1; on either other involution's fixed-point pair the product is +1, since g exchanges those points and the two factors invert. Neither change depends on the multipliers at the other free orbits. Consequently the multipliers can be composed to realize all eight endpoint sign patterns, with the full norms still agreeing.

The existence of generic sextic extensions in the connected marked open uses exactly the jets in the linked proof: restrictions have simple zeros, one per free orbit for each family, none at the fixed pairs, and the independent quartic kernels adjust transverse derivatives. Using more than one distinct free orbit does not change those hypotheses. For each sign pattern the lifted section meets the coordinate curves at the three unbranched endpoints only, all with multiplicity one. Its strict-transform class is integral. Transport each class separately to the pinned surface through the smooth family; the positive coordinate classes are *globally marked*, so their three intersection numbers do not depend on the chosen transport. This does not assert simultaneous algebraicity of the transported classes on the pinned surface.

Take W_i from the pattern with a plus only at i. Then W_i · C_j^+ = delta_ij. In particular the positive coordinate sublattice is a direct summand of the integral cohomology lattice as an abelian group: the three pairings against W_i give a retraction. Every fraction of a combination of the C_i^+ is detected unless every coefficient is divisible by the denominator. This does not split the intersection form orthogonally, recalculate glues involving nodes or all six sheets, or construct the missing fourfold residue.

## What to mark in the Ferrers diagram

For a legal Zeckendorf support Z, put n=sum F_k, B=sum F_(k−1), Q=n²−nB−B² as in the archived norm fiber. At a split prime p with roots r,1−r of X²−X−1, the two marked reads are

    n−rB = sum_(k in Z) (1−r)^(k−1) mod p,
    n−(1−r)B = sum_(k in Z) r^(k−1) mod p.

This follows by matching the first two terms and the Fibonacci recurrence, so the marks can be read directly from the occupied Ferrers widths. Their product is Q. If p occurs exactly once in |Q|, precisely one vanishes: if both did, the two conjugate prime valuations would make p² divide Q (equivalently r−(1−r) is a unit, forcing n and B both zero mod p). In the norm-Euclidean golden ring each choice of which prime ideal above p receives the factor contributes one seed on the fixed norm rail, by the archived seed count and its ideal bijection. For higher exponents, the corresponding local valuations at the two roots record the allocation, with sum v_p(Q); the mod-p zero alone need not suffice.

Here is the exact three-prime example Q=−6061=−11·19·29. Read the roots 4,5,6 as the negative marks at these primes, their partners as the positive marks. Choosing the other local factor at just one prime changes that named bit without changing the norm. The W_i on the geometric side are the dual checks for the same abstract pattern of *labeled choices*, not maps between the two underlying objects.

| Marks at 11,19,29 | n | B | Occupied indices (descending) |
|---|---:|---:|---|
| +−− | 4871 | 3011 | 19, 15, 10, 8, 4, 2 |
| +++ | 5083 | 3142 | 19, 15, 13, 10, 4, 2 |
| −+− | 5685 | 3514 | 19, 16, 14, 11, 9, 7, 4, 2 |
| −−+ | 6253 | 3865 | 19, 17, 14, 11, 6, 2 |
| ++− | 7677 | 4745 | 20, 15, 13, 10, 7, 2 |
| +−+ | 8444 | 5219 | 20, 17, 10, 8, 5, 2 |
| −−− | 9444 | 5837 | 20, 18, 11, 5, 2 |
| −++ | 9855 | 6091 | 20, 18, 14, 11, 9, 5, 2 |

Enumerating n<2·6061 with smallest occupied index 2 gives these eight seeds; the bound and exact fiber size also follow from the archived theorem. In particular the all-plus row and the −++ row are visibly different Ferrers diagrams of exactly the same norm. Retaining the three named root reads distinguishes all eight; erasing any one leaves pairs. In geometry it is the three integral witnesses, not the fact that the norm is equal, that detect denominators. The arithmetic example is a comparison of the information lost, not a proof of geometric saturation.
