# Composite-period repair balls and the 9-carousel minimum layer (pass 120)

Directory 000059: operational technology content excluded; independent cyclic tournament mathematics. Extend the [all-odd quota theorem](https://github.com/eliottcassidy2000/math/commit/6cd940e97225511bac9d7df4443becf48c13a8b8) from existence to an exact minimum-orbit census for the innermost size 9 with any one odd outer carousel.

## A periodic code with exact minimum distance
For an alphabet of a>=2 labels, let B be the set of nonprimitive words of odd length q>=3. Let p be the smallest prime divisor of q. Then distinct words in B have Hamming distance >=p, and the bound is exact.

Every nonprimitive word is invariant under the subgroup of some prime order dividing q. If two words share one such subgroup, any discrepancy is repeated on a whole cycle of length >=p. Otherwise choose distinct prime subgroups of orders l,k. On each orbit of their generated subgroup, write positions as an l x k CRT board. The first word is constant along l-lines, the second along k-lines. If the first word is nonconstant across its k labels, then for every one of the l opposing labels there is at least one mismatch. If it is constant, a single differing opposing label costs k mismatches. Thus a board with disagreement costs >=min(l,k)>=p. Equality: two words invariant under the order-p subgroup which differ on one orbit.

Consequently all radius t< p/2 Hamming balls about B are disjoint, even when periods overlap. Writing P_q(a)=sum_{d|q}mu(d)a^(q/d)/q, |B|=a^q-qP_q(a). The number of primitive rotation types at distance at least t+1 from any nonprimitive word is exactly

    [a^q - (a^q-qP_q(a))*sum_{j=0}^t binom(q,j)(a-1)^j]/q.

Distance to the periodic code has its first t shells given exactly by these sphere sizes. For binary words a weighted version subtracts, for each nonprimitive word of weight w, the polynomial sum_{i+j<=t} binom(w,i)binom(q-w,j)x^(w-i+j) from (1+x)^q, then divides by q. The nonprimitive weight counts themselves follow the weighted primitive necklace formula in pass119. This is a precise order-independent combination of distance, periodicity and weight.

## The 9-carousel
At maximal radius3 and minimum weight3 in C9, the ones choose one high digit over each residue mod3. There are 27 transversal masks and exactly three rotation types A={0,1,2}, B={0,2,4}, C={0,1,5}. Each type has pairwise orbit distance exactly2 (two can align two of their three sites, but none are the same orbit). Directly all have radius3: any nonidentity rotation symmetry contains the order-three subgroup and each orbit needs one edit to become monochromatic.

In the outer q-carousel every innermost child must be one of these types if total weight is minimum. If the type word is within one Hamming edit of a nonprimitive word, align that one child to the repeated type, costing at most2 leaf changes, so radius3 fails. Conversely if a leaf repair of at most2 produces nontrivial symmetry, it cannot act solely in one child (radius3). A root prime-order cycle has >=3 child blocks, so in every such cycle at least one block remains unchanged. The target orbit type throughout that cycle must be the unchanged child's type. Each mismatching original type costs >=2 leaf edits. Thus at most one type mismatch is possible in total, the type word is within Hamming distance1 of a periodic word. This proves equivalence without assuming that the repaired mask itself retains weight.

Take a=3,t=1 in the disjoint-ball formula. Exact number of minimum-weight, maximal-radius orbit types:
```
q    nonprimitive words    robust types
3    3                     2
5    3                     42
7    3                     306
9    27                    2130
11   3                     16098
15   267                   956042
21   2211                  498107530
```
This explains why the first outer 5 changes the width from 2 to 42, without claiming it is the unique interpretation of either number.

## Three source-first roots
- [CA periodic sample versus singleton parity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ca-periodic-sample-lift-versus-singleton-parity.md): detect genuine periodicity, not parity alias.
- [Sparse-center book packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-repair-sparse-centers-linear-packing.md): disjoint repair balls despite shared possible period divisors.
- [De-drifted prime tape Hamming distance](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/de-drifted-prime-tape-hamming-distance.md): periodic baseline subtracted before measuring actual repair.

The l x k comparison board also complements Shannon's affine direction and tensor-order-ideal seam work: a cross-board minimum discrepancy is exact even though the board's two marginal alphabets may differ. No inference about prime tape randomness or Chan–Pak is made.
