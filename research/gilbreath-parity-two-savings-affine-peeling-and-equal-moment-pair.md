# Saving two parity reads: affine peeling, not just a radical

[Cauchy's second-moment obstruction](https://github.com/eliottcassidy2000/math/blob/65342a232ddf4e17d5c8f748a882fbb45ba98e75/research/gilbreath-parity-saving-two-radical-obstruction.md) identifies which first queries can leave enough degree slack on both branches. A nonzero radical need not give a usable full tree. There is an exact geometric test and a pair of functions with the **same** acceptance size, first and second parity moments, and Boolean degree, but different optimal parity depths. This is a general Boolean observation, not a claim about the actual prime array.

## Exact criterion for an accepting partition

Fix disjoint affine k-flats P_i=a_i+U_i in F₂^n. One can realize these flats as the accepting leaves of a parity tree of depth at most n−k exactly when the following recursive procedure never gets stuck.

1. For the present collection S form W_S=Σ_(i∈S) U_i, and group its flats by a_i modulo W_S.
2. A group of one flat is finished once that flat is isolated. If |S|>1 and all flats are in one group, reject this partition.
3. Otherwise recurse separately on the nonempty groups, inside their affine cosets of W_S.

The rule is polynomial for a given partition, with just linear algebra, not a search over possible first parity queries. For necessity, every parity used before two designated leaves diverge must be constant on each of their flats; throughout the common stage all the masks annihilate W_S. Two flats in the same coset are invisible to such masks. More formally, if all cosets coincide, no query can produce two nonempty collections and no tree can isolate the leaves; if some groups differ, restrict a successful tree separately to each coset and skip constant queries. For sufficiency ask a basis of the quotient coordinates in the current domain, so its answer either locates the coset or rejects. Iterate within each coset. Once one flat remains, test its remaining affine equations. Each nonconstant query reduces the affine-domain dimension by one, and no branch is reduced below dimension k. The total depth is at most n−k.

Consequently an arbitrary f has depth ≤n−k iff its accepting set admits **some** partition into affine k-flats that passes this test. For the forward direction subdivide any larger accepting leaf into affine k-flats by further parity queries, staying within the same depth budget. The standard affine-leaf correspondence is the only decision-tree fact needed (see [O'Donnell's treatment](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf#page=73)); the test concerns when an arbitrary disjoint partition is actually implementable by a tree.

## Explicit two-savings tests for 4, 8, or 12 accepting points

Set k=2. If the accepting cardinality is four, the test is one affine plane. If it is eight, the test is any partition into two affine planes: disjoint flats have different cosets modulo the sum of their directions, so one parity separates them. If there are eight points in one affine 3-space, the exact cost is n−3; otherwise a successful plane pair gives exact depth n−2 by leaf size.

For twelve points the test is a partition into three affine planes whose offsets are **not all equal modulo the sum of their directions**. Any proper split leaves at most two planes, and those can always be separated. If this holds the exact depth is n−2 because twelve is not divisible by eight. If any of the tests fails, even acceptance still guarantees depth n−1. In particular a list of twelve marked accepting points can be checked using just its actual four-point parallelograms and their direction spaces.

## Same second moments, different optimal decision depth

In F₂^7 let e₁,…,e₇ be the standard basis. Use directions U₁=⟨e₁,e₂⟩, U₂=⟨e₃,e₄⟩, U₃=⟨e₅,e₆⟩. The bad support is the disjoint union
```
U₁,   e₅+U₂,   e₁+e₃+U₃ .
```
The good support translates only the third plane by e₇. Both have twelve accepting points and all first moments zero mod two. The second-moment contribution of any plane a+⟨u,v⟩ is uvᵀ+vuᵀ, independent of a. Hence both Q matrices are the three disjoint exchange pairs on the first six axes and zero on the seventh: rank six, radical ⟨e₇⟩. Both Boolean degrees equal 7−2=5 by the complementary-monomial moment relation.

In the good support the e₇ query splits the planes 2+1; depth five is attained. In the bad support, any three-plane partition has direction sum containing im Q, since each plane's Q contribution has image in its two directions. The sum has dimension at most six, so must equal the first-six-coordinate space. All accepting points are in that one coset. **No alternative three-plane partition can peel.** Thus the bad support has depth six in spite of its degree five, a nonzero radical, and the same first two moment levels as the good support. Equivalently the only radical query is wasted on a constant coordinate of the accepting support; the remaining six-bit problem has a nonsingular second moment. The replay directly searches for affine query trees and checks the plane criterion on 270 additional small supports.

## Archive comparisons

- [Moment-matched dice margins](https://github.com/eliottcassidy2000/math/blob/8d81799246370904bd142ff601e120a86b8b1070/research/jeffries-moment-matched-dice-sharp-common-alphabet.md): the same listed moments can support different relational readouts. Here the difference is a marked quotient split rather than a higher margin.
- [Farey cell moment decomposition](https://github.com/eliottcassidy2000/math/blob/2e03037b7e8ab1c8835d723c1eb9cb538345592d/04-computation/lean/TournamentH7/TournamentH7/LRCFareyCellMoment.lean): first obtain the relevant cell decomposition, then combine local moment facts. A decomposition that cannot be exposed by a parity split does not yield a decision tree.
- [Mixed polar tensor peeling](https://github.com/eliottcassidy2000/math/blob/c8336eea8d816db0b1d0a4253fb09a3ec66ebef0/research/polar_tensor_four_deleted_directions_mixed_peeling_exact_20261214.md): actual coplanar parts matter more than a total deletion count. Here the affine offsets after quotient by the active directions determine exactly whether a split can occur.

No supplied cyclic or prime chart is asserted to have this sparse accepting support.
