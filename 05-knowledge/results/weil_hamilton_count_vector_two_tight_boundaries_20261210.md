# The unit-wrap count-vector theorem at q=M and q=M−1

December 10, 2026. Consider q≥3 physical sites, unit wrap +1, and B ordered matching layers with prescribed counts \(n_1,\dots,n_B\) of adjacent swaps. Let \(M=\sum_i n_i\). Write the product in Gauss's convention \(P=R T_1\cdots T_B\), rightmost factor applied first; reverse the cyclic convention for −1. Extend the [spare-site count-vector theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796939790461389) as follows.

**Theorem.** At q=M or q=M−1, a Hamilton configuration exists exactly when M is even and every \(n_i\le\lfloor q/2\rfloor\). At q=M−1 every feasible profile is attained with **exactly one double start** and all other starts singleton. At q=M a feasible profile is attained by all singletons except when \(n_b=M/2\) for an interior occupied layer b (some positive count below and above b). In that exceptional case all singletons are impossible, and exactly one double and one empty start suffice. Layer labels need not all be occupied.

## Local certificate

Use the [time-split port matrix](https://github.com/eliottcassidy2000/math/commit/0b79c9408832eea7a26335f3524315e687057cc6): the product is Hamilton iff its binary interlacement matrix is nonsingular. Distinct nonadjacent starts do not interact in unit wrap. Adjacent distinct starts contribute entry \([i<j]\) from left layer i to right layer j in cyclic order. Two occurrences at the same start contribute the exchange matrix J with zero diagonal and unit off-diagonal. A neighboring start must have a disjoint set of layer labels for legality. In particular the parity of M is necessary (alternatively, all q-cycles have the same sign); the layer count bound is the matching capacity of a physical cycle.

A singleton pair \((a,b)\), \(a<b\), is a nonsingular block when isolated by descents from neighboring blocks. A double gadget \(a,\{b,c\},d\) with adjacent label sets disjoint can be treated by eliminating J at the middle. It connects its endpoint singletons precisely when
\[
[a<b][c<d]+[a<c][b<d]=1\quad\text{in }\mathbb F_2.
\]
This follows by multiplying the left row and right column against \(J^{-1}=J\); there are no diagonal changes. Therefore if these endpoints have no other interblock contacts, a successful gadget contributes a nonsingular block. This is the same local inverse as the [three-layer bridge](https://app.slack.com/archives/C0CR5PHT4LR/p1796939758315799), with arbitrary endpoint labels.

To pair a multiset of 2m occurrences into pairs of unequal labels, the only condition is largest multiplicity at most m: take one each from the two largest remaining multiplicities. Any label of multiplicity m must be among those two, leaving largest multiplicity at most m−1. Iterate.

## q=M: one guarded bridge is sometimes necessary

Set m=M/2. When no interior occupied label is saturated (has multiplicity m), remove one occurrence of the minimum occupied label L and one of the maximum H as a reserved pair (L,H). The remaining multiplicities are at most m−1, since any saturated label was L or H. Pair the rest and write each pair in increasing order. Sort the pair blocks with decreasing first label and put the reserved pair last. Every internal junction is a strict descent, and the final H is greater than any first label. These all-singleton blocks are a Hamilton witness.

If an interior b is saturated, all-singletons means every start is occupied and half have mark b. No two b starts can be adjacent; they must therefore alternate with non-b marks. In this arrangement every other mark can interlace only with its preceding b if the mark is above b, or its following b if the mark is below b. Since both signs occur, some b has a below-b predecessor and an above-b successor, and some other b has neither incident interlacement. Equivalently, the cyclic sign word has both transition directions. This produces an isolated chord and rules out Hamilton. Thus at least one double is necessary.

Take one occurrence below b, one above b, and two occurrences of b to build the gadget \(b,\{\text{below},\text{above}\},b\); it is nonsingular by the formula above. Pair each remaining b with a remaining non-b occurrence. Place all \((b,\text{above})\) pairs first, then the gadget, then all \((\text{below},b)\) pairs. Put one empty start at the cyclic junction. The internal junctions are strict descents, and the empty start isolates the endpoints of the whole list. Exactly M sites have been used: a four-mark gadget on three sites and one empty site compensate. This also covers m=2 and empty groups on either side of the gadget.

## q=M−1: fuse two pairs without a guard

Here all multiplicities are at most m−1. Reserve (L,H) again, make the sorted pair blocks, and keep (L,H) last within the group of pairs whose first label is L. There are at least two distinct first-label groups, since one group alone would require m occurrences of the same label.

One can arrange the order inside the groups so that a junction between **different first labels** also has **different second labels**. Indeed, if the wrap junction never has this property, every pair that can be placed first in the first group has second label H. If a junction to the next group never works, every pair that can be placed first there must then also have second label H. Propagate through the groups; in the final group, every nonreserved pair can be first, and the reserved pair already has second label H. This would force all m pairs to have second label H, contrary to the multiplicity bound.

For the chosen junction write the pairs \((a,b),(c,d)\). We have \(b>c\), \(a\ne c\), \(b\ne d\). At a nonwrap junction \(a>c\); at the wrap junction \(b=H>d\). Thus the term \([a<c][b<d]\) vanishes, while \([a<b][c<d]=1\). Replace these two pairs by the three-start gadget \(a,\{b,c\},d\). The disjointness conditions on neighboring label sets follow from the strict inequalities and the two distinctness conditions. The outer labels have not changed, so the previous descent junctions still isolate every block. This is a Hamilton witness on exactly M−1 sites with one double. Fewer than one double could not place M occurrences on M−1 sites.

## Replay and scope

Directly form each layer matching and append it to the rotation by swapping the two corresponding entries of its image array. Test that the orbit of zero has length q. This replay checked the constructed witnesses on 292,280 ordered profiles for 2≤B≤7, 4≤M≤16 even, both boundaries, keeping every capacity-allowed profile. A separate exhaustive enumeration of matching tuples checked the minimum number of coincident uses across 334 profiles in the small range q=3,…,11, B=2,3,4 (omitting B=4 at q=10,11).

This is a count-vector support theorem, not a classification of all realizations. The [four-layer even sector](https://github.com/eliottcassidy2000/math/commit/ad791a834ddfed96f31d9ebb51c033b521e70eb2) has a genuinely cyclic exception invisible after a cut; here we explicitly manage the wrap through the reserved extreme pair. The [singular block gluing formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796939840704649) and [all-cycle near-antipodal spectrum](https://github.com/eliottcassidy2000/math/commit/ccd69d146b32d6e513303e9c166826dd94877b37) suggest retaining nullity instead of claiming all configurations at these profiles pass. No assertion is made about q≤M−2.

## Three archive draws

* [Hall–Smith Ferrers compression](https://github.com/eliottcassidy2000/math/commit/d84dfe3d0ef0752d4385704e8988ab436f0ccbdd): reserve a slot before matching. Here the extreme pair is reserved before applying the largest-multiplicity criterion.
* [Directed-triangle path-cover slots](https://github.com/eliottcassidy2000/math/commit/0d698da864580c0b952412f3a69e8a4eae144138): distinguish same-slot from separate-slot placement even at identical label counts. Here two separate pairs fuse in one slot only at a junction with different first and second labels.
* [Hopf Pachner patch replay](https://github.com/eliottcassidy2000/math/commit/9bc2b8535b3bd0f0775463006a87a3fb71ccda80): check the exact boundary before replacing the interior. Here the fused gadget has the original two outside labels, so neither neighboring seam needs to be reoptimized.
