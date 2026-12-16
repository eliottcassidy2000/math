# Gewirtz palette trades cannot use eight or nine strips: reshuffle rank at least 73

**Conditional finite-equivalence obstruction.** On a Moore(57,2) edge with two Gewirtz marks, the reshuffle rank is **at least 73 over every field**. This excludes the surviving [8+11 and 9+10 rank-72 bank profiles](https://github.com/eliottcassidy2000/math/blob/ef38c7cd9e3515c7e579eef6b18e3e282c9f36c5/research/moore57-seven-strip-palette-mixing-rank-at-least-72.md). Rank 73 and the existence question remain open.

The finite calculation is on the fixed 56-point Gewirtz permutation group, not on Moore completions. It shows no two disjoint banks of at most nine pairwise pointwise-disjoint permutations have the same union of graph supports. Any common strip in two banks could be deleted first; thus there is no nontrivial exchange of at most nine strips. Here pointwise disjoint means two permutations have different outputs at *every* named input.

## Normalize one new strip, then account for all agreements

Write A for the old bank and choose any new strip. Compose values by its inverse, making that new strip identity. The old bank still consists of automorphisms of the named Gewirtz graph. Its fixed-slot sets partition the 56 names, and any two old members are pointwise disjoint. Other new strips must be derangements. The fixed-point census on nonidentity elements of the [pinned GAP PrimGrp (56,5) action](https://github.com/gap-packages/primgrp/blob/6e7eef8e1cc237d47ac43e568af6188455d42ffa/data/gps1.g) is

```
fixed slots       0      1      2     4    6    8   14
elements      40920  16128  16520  6300  336  315  120
```

The [standalone replay](../04-computation/moore57_gewirtz_small_palette_packet_veto.mjs) verifies all the following group facts by exact permutation closure and adjacency-by-disjointness:
- No two 14-fixed elements, or a 14-fixed and an 8-fixed element, are pointwise disjoint.
- At most three distinct 8-fixed elements are pairwise pointwise disjoint. With one, two, or three prescribed compatible 8-fixed elements, one cannot additionally fit respectively seven, five, or three mutually compatible 6-fixed elements.

Without a 14-fixed strip, a bank of eight has total at most 3·8+5·6=54. For nine strips without a 14-fixed strip, there must be one, two or three 8-fixed strips. To reach 56 the respective required numbers of 6-fixed strips are at least eight, six, or four: subtract from the weight where all remaining strips have six, and note that the next possible fixed count drops by at least two. Each requirement is impossible by the verified compatibility facts. With a 14-fixed strip, at most seven old strips give total at most 14+6·6=50. Consequently an eight- or nine-strip exchange requires a unique 14-fixed strip in its normalized old bank, regardless of which new strip was chosen as the identity.

All 120 elements fixing 14 slots are conjugate in this action, verified by conjugating the named first generator. Fix that one as a. An eight-strip bank then needs seven compatible 6-fixed strips; there are 24 ways to choose them after fixing a. A nine-strip bank can only have the three fixed-slot patterns
```
14 + 7·6 + 0;
14 + 6·6 + 4 + 2;
14 + 5·6 + 4 + 4 + 4.
```
The replay enumerates the 5-, 6-, and 7-cliques of 6-fixed candidates disjoint from a (504, 168 and 24). It fills the remainder from disjoint fixed-address sets and checks full disjointness, not just fixed sets. The only nine-strip pattern that survives as an old bank is the first, with 9,552 old banks.

## No union supplies its necessary extra strips

For any other new strip Q, normalize with Q instead of identity. Its old bank must again have a unique 14-fixed element. Thus Q equals P·g for some member P of the old bank and some 14-fixed g (using inversion does not change the set of 14-fixed elements). Test these at most 9·120 candidates for a derangement fully supported on the old union. Count distinct candidates, since duplicates cannot supply different strips. The replay finds
```
old bank size     number of old banks     additional candidate counts
       8                  24              0 in every case
       9               9,552              0 in 9,504 cases; 1 in 48 cases.
```
These are upper bounds on available candidates (the replay need not remove old strips). They are below the required seven or eight. No assumption about a second axis is needed for this local trade obstruction, only that the permutations belong to the same marked Gewirtz action.

## Convert the veto to rank

Apply the [persistent-palette rank lemma](https://github.com/eliottcassidy2000/math/blob/c7aa0630c9572de7efd4d3b9c6abecc523446d7e/research/moore57-double-gewirtz-persistent-palette-rank-at-least-63.md). Start from the 55 strips in a first star and add later star partitions. In a connected overlap component of newly split old parts, let a be the number of those old parts and b the number of new parts. The rank increment, after quotienting by functions constant on the old parts, is at least b−1 over every field; cardinality implies b≥a. If b>a, this pays at least a. If b=a then the union of the b new parts is exactly the union of these a old parts, and none is a common unsplit part. It is a genuine equal-size trade on that union, so a≥10 by the computation. Thus in all cases b−1≥9a/10. Writing m for persistent colors and r for reshuffle rank gives
```
r−55 ≥ ceil(9(55−m)/10).
```
The [marked double-Gewirtz displacement constraint](https://github.com/eliottcassidy2000/math/blob/b1fb9ed0da3d8f3aa033c14a48fd8bcf3955bffe/research/moore57-double-gewirtz-rank-at-least-65-saturating-mark-budgets.md) has m≤36, proving r≥73. If rank 73 is attained, it requires m≥35 and the same displacement census gives exactly m=36 and undirected overlap 2,900. The rank budget then permits only one balanced overlap component in the incremental proof: each such component uses at least ten of the 19 lost base colors; at least one is needed to save the one rank unit below 19. This does not assert that a rank-73 bank exists.

That result keeps three older proof moves: the [marked duad-cycle profile](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/duad-torsion-marked-cycle-and-witt-profile.md) keeps the return's named fixed slots; [signed Ferrers addresses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-signed-address-smith-loss.md) require a named lift before accounting for a rank loss; and the [static-pair trade bound](https://github.com/eliottcassidy2000/math/blob/352df7e59ddc672a4a0d3bd66347b1368bb010b3/research/moore57-grid-trades-seventy-six-lines-four-sector-static-pairs.md) charges the withheld comparison sites as part of the same budget. Here the charged sites are precisely the 56 disjoint agreement slots.
