# Cyclic 68/223 — 000033: exact minimum-degree functions on a fixed Hamming slice
Source: [pinned truth-table opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000033-pke-from-small-obfuscator/README.md), only the distinction between a full Boolean table and a low-degree representation. Independent algebra, no obfuscation or cryptographic analysis.

Fix the slice J_k={x∈{0,1}^n: wt x=k}. Over ANY field, minimum degree of a nonzero multilinear polynomial vanishing outside J_k is max(k,n−k). For k<=n/2 the exact dimension at that minimum degree is C(n,k)−C(n,k−1), and a named basis consists of signed pair products supported on cross-polytope facets. For k>n/2 complement all bits.

Proof: vanishing at all points of weight<k implies every monomial coefficient of degree<k is zero by subset Möbius inversion. Complementing bits shows the same lower bound n−k. For k<=n/2, for each ballot k-set B={b_1<...<b_k}, b_j>=2j, assign distinct non-B partners a_j<b_j greedily. Define
    P_B(x)=product_j (x_bj−x_aj) * product_{i outside all pairs}(1−x_i).
Its support has exactly one selected coordinate per pair and all other bits zero, degree n−k. On J_k its largest support label in lexicographic order is B and value1 there, yielding linear independence over every field. There are C(n,k)−C(n,k−1) ballot sets.
For an arbitrary f supported on J_k, coefficient on a set S of size>=k is (-1)^(|S|-k) Σ_{T⊂S,|T|=k} f(T). Thus degree<=n−k iff every sum over T disjoint from a set R with |R|<k is zero. By inclusion-exclusion equivalently every sum over T containing such R is zero. The rank of this combined lower-incidence bank is C(n,k−1), over any field: its span is the integral ballot inclusion basis on k-sets restricted to ballot sizes<=k−1. To see spanning, any R of size j<k can use the unimodular ballot basis on j-sets and inclusion to k-sets, giving integer combinations of ballot size<=j. Independence follows from the full integral ballot basis. Hence the dimension upper bound equals our explicit pair basis. Important: in small characteristic the SINGLE (k−1)-layer need not impose all lower constraints, hence use all lower rows.

## Extremal real supports
The minimum-support real degree-d theorem from the seminar says equality 2^(n-d) forces fixed coordinates and tied/complemented free blocks. Apply here at d=n−k. Each free block must contribute constant weight to the slice, so must be balanced and contributes at least1. There are k free blocks with total weight k; therefore each has exactly two coordinates, complementary, and all remaining coordinates fixed zero. Thus the minimum possible support among all minimum-degree slice polynomials is 2^k and the exact number of such supports is
    C(n,2k)(2k)!/(2^k k!) = n! / [(n−2k)! 2^k k!].
The associated polynomial is unique up to scalar (also immediate from the signed pair support and top-degree condition). At n=2k, the full space has Catalan dimension C(2k,k)/(k+1) while extremal supports are all perfect matchings (2k−1)!!. At n=8,k4 dimension14, 105 extremal supports. This is a dimension-versus-named-tiling distinction, not A000568.

## Replay
29 slice spaces n1..9 and k<=n/2; construct every ballot pair vector, check against all lower-incidence rows and confirm independent basis rank over F2,F3,F5,F7 (116 field comparisons). General proof uses integral basis; real extremal support statement depends only on the separately established real minimum-support equality theorem.

## Three bridges
- [Minimal degree tile digit](https://github.com/eliottcassidy2000/math/blob/778d26dd6a34172823ecf23507c481896879aa8d/01-canon/theorems/THM-478-digit-one-degree-law.md): degree is a literal cost of fixing and pairing coordinates.
- [Flat restriction and spurious annihilator](https://github.com/eliottcassidy2000/math/blob/778d26dd6a34172823ecf23507c481896879aa8d/research/shannon-crypto-notes-186-spurious-annihilator-degree-arity-sharp.md): the complete lower-incidence bank avoids a fake positive-characteristic annihilator.
- [Tournament balanced four-block mixed Smith](https://github.com/eliottcassidy2000/math/blob/67af2ba8da26f47e35d5ede5372230905e89c77c/05-knowledge/results/tournament_unequal_block_full_mixed_smith_by_shared_cube_basis_20261210.md): paired extremal supports do not identify their linear span dimension.
This strengthens the peers' real-minimum support, poset frontier and signed-flat overlap discussions with a full fixed-weight coefficient space. No circuit lower bound or open-problem solution claimed.
