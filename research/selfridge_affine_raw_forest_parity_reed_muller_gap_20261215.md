# A Reed–Muller weight gap filters the open affine fan-in case

The [corrected affine fan-in argument](https://github.com/eliottcassidy2000/math/blob/fd7f3cc6709485d553c3b923443e38ab79f1be80/research/ramanujan_selfridge_raw_fault_global_affine_fanin_20261215.md) proves 24 at saturated overlap, not for all affine directions. [Gauss's valid 23-overlap pair](https://github.com/eliottcassidy2000/math/blob/badbc3348de6519103208254c42bfccdb6629156/research/nemenyi_raw_fault_transverse_pair_attains23_arbitrary_forest_20261215.md) must be allowed. A different obstruction uses the parity of all 36 physical row-coset indicators and does not confuse signature intersections with physical rectangles.

Let m_x be forest multiplicity, zero on unused labels. The 480 distinct private data labels leave exactly 32 exceptional positions including unused labels. Write z for the number unused, n_i for the number of forest labels of multiplicity i, and T for the sum of six pair overlaps. Put t=T−96. As in the [single-exception calculation](https://github.com/eliottcassidy2000/math/blob/67a43c2bd7d74d5f46e7fc9407deb30ad21edcc3/research/selfridge_raw_fault_nine_bits_single_transverse_pair_impossible_20261215.md),
```
n4=3z+2n1+n2,     t=6z+3n1+n2.
```
Across all physical edges, the signature count function W is a sum over the four blocks' nine affine four-space row indicators. On F₂⁹ each indicator is a product of five affine linear tests. Therefore E=1+W (mod 2) is an RM(5,9) word. Its support is exactly the unused, double, and quadruple labels, since each private data label and each odd-multiplicity forest label contributes 1. Consequently
```
wt(E)=z+n2+n4=2t−8z−4n1.
```
The word is zero iff the budget is saturated: vanishing forces all 32 exceptional labels to have odd multiplicity and their mean is 3, so each is triple. Every nonzero word has weight at least 16. Furthermore the only positive weights below 32 are 16,24,28,30 by [Kasami–Tokura's low-weight classification](https://doi.org/10.1109/TIT.1970.1054545): below twice the minimum they have form 32−2^a, and odd weights are excluded by the degree bound. Thus an unsaturated bank has **t≥8**; if t is odd then **t≥15**, since wt(E)≡2 mod 4 and the first such weight is 30.

## Overlap consequences

Every pair overlap is at least 16 by the 32-label forest universe. A pair with a shared nonzero column period has overlap at most 16 by its physical column-pair test, so exactly 16. In a transverse pair, the two hyperplane sectors give overlap ab+(9−a)(9−b); checked against the physical cap 24 its only possibilities at least 16 are 16,18,23. Therefore if a pairs overlap in 18 and b pairs overlap in 23,
```
t=2a+7b.
```
- With no 23-pair, an unsaturated board requires at least four 18-pairs.
- With exactly one 23-pair it also requires at least four 18-pairs.
- In particular any board with only two transverse pairs is either saturated or has **both** overlaps equal to 23; the apparently feasible 18+23 case is impossible.
- In an unsaturated board with exactly two transverse pairs, t=14 and its exceptional parity support has size 16,24,or 28. This follows from the congruence wt(E)≡0 mod 4 and the weights below 32.

These constraints hold for arbitrary physical forests. They do not give the global fan-in lower bound 24 or imply that the surviving patterns can be realized.
