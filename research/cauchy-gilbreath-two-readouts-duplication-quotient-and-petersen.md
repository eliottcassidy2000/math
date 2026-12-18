# Exactly when a duplicated comparison repairs the two-palette obstruction

The [Pascal two-color criterion](https://github.com/eliottcassidy2000/math/blob/69a32f332c5fa79a474171037948cb05b1748899/research/gilbreath-pascal-two-color-cut-certificate.md) asks for two edge-disjoint T-joins on a comparison graph, where T is the set of known labels appearing in the target XOR, with the zero pin included if necessary. This note prices extra independent physical comparisons of existing pairs, not error correction for a corrupted underlying input.

## Exact quotient repair formula

For each even-degree spanning subgraph H of the given graph G (isolated vertices included), contract its components and mark a quotient vertex iff that component contains an odd number of T. Call the resulting terminal set T_H. Give each remaining edge the price of taking one additional independent comparison of its endpoints. Then
```
minimum price to obtain two disjoint T-readouts
 = min over H of the minimum price of a T_H-join on G/H.
```
A disconnected quotient component with odd total marks has price infinity. In a subcubic G the only possible nontrivial components of H are vertex-disjoint cycles, so the formula searches cycle packs and then a parity-routing problem on the quotient. Positive or zero edge prices both work.

For necessity, take the union of the two physical T-joins in any successful bank. At most one copy per color of the same pair is needed (two cancel). The edges used once form an even-degree H, because the union has even degree and every edge used twice disappears modulo two. Contract H. The doubled pairs connect its components, and each connected union component contains an even number of T. Thus the doubled pairs contain a T_H-join (for example take a spanning tree in each resulting component and retain tree edges according to the parity across their cuts). Their price is at least the stated minimum. For sufficiency take the H edges once and each quotient T_H-join edge twice, physically duplicating that comparison. This union has even degree and every connected component contains an even number of T. Split its edges into a T-join and its complement: they read the same XOR independently. This is both a lower certificate and an explicit repair recipe.

## Petersen has exactly one obstructed query and one universal repair

Use standard labels a_i,b_i (subscripts mod 5), outer edges a_i a_(i+1), inner edges b_i b_(i+2), spokes a_i b_i. The following marked facts refine the [Petersen all-vertex obstruction](https://github.com/eliottcassidy2000/math/blob/e74f45211fb9fe0ce7c94332d681bc74b2d94293/research/littlewood-gilbreath-petersen-two-erasure-no-disjoint-readouts.md):

1. **Every proper even target set already has two disjoint readouts.** Choose a vertex x outside T. Removing a_0 leaves the 9-cycle a_1,a_2,a_3,a_4,b_4,b_2,b_0,b_3,b_1,a_1. Rotation and the symmetry a_i→b_(2i), b_i→a_(2i) transport it to any x. This Eulerian component contains all of T. Thus exactly one of the 512 even queries fails without repair.
2. **All ten vertices need a duplicate.** An even spanning subgraph covering all vertices of the cubic graph is a 2-factor. A complementary perfect matching has an odd number of spokes. It cannot have three, because the two remaining indices would have to be adjacent both in the outer and in the inner pentagon. Five spokes leave two odd cycles. One spoke, after rotation say a_0b_0, fixes the remaining matching on each of the two four-vertex paths. Its complement again consists of two pentagons, one being a_0,a_1,b_1,b_4,a_4,a_0. Every 2-factor therefore has odd terminal parity in each component.
3. **One duplicate is enough, even for all queries with the same repair.** Take both pentagons and double one spoke. This is a connected spanning even subgraph in the augmented bank, so it supports a split for any even target. The repair is fixed before the query, while the red/blue split may depend on T.

For comparison on K_(2,3), with simple edges, exactly two of the sixteen even queries fail without repair: the three midpoints together with either one of the two branch vertices. A 4-cycle plus a doubled edge to the unused midpoint makes a connected spanning even subgraph, hence one fixed duplicate again works for all queries. Petersen hides the obstruction from *every proper* terminal query, unlike that fork.

## Archive crosswalk

- [March Petersen matching geometry](https://github.com/eliottcassidy2000/math/commit/555061aa5ed7941c68950ad9bfab58387bfb88cf) gives the two pentagon shores. The new mark is the parity of the target in each shore after contraction.
- [July even-graph/T-join split](https://github.com/eliottcassidy2000/math/commit/08ee889d45da7e757c0841986c32275effd75567) separates a null boundary from a specified one. Here these become the singly used part and the quotient repair, respectively.
- [July feedback-deletion warning](https://github.com/eliottcassidy2000/math/commit/ebcefc58315123a838769ee8dbcfdbb71f58d29c) distinguishes a fixed bank from query-specific choices. The one duplicated edge above is uniform; the partition is not advertised as a single split that reads every target.

The model is exact for binary comparisons with freely varying labels. It does not control the prime inputs to Gilbreath’s triangle.
