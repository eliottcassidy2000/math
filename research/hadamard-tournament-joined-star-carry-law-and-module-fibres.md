# Shared tournament stars, and the fibres between zero and higher views

This extends the [shared two-mask comparison](https://github.com/eliottcassidy2000/math/commit/4a4510893fe16ee13612658ee5dceda5492802c6), the [module identity](shannon-tournament-shared-carry-module-identity.md), and the [two-vertex Chan–Pak closure](erdos-tournament-private-carry-minimum-banks-chan-pak.md). These are fair-bit carry observers, not a probabilistic model for prime gaps.

## Moving from a singleton to its complement

Give every named arc an independent fair sign ξ. The carry character of a singleton {i} is the product X_i of outgoing signs; that of its complement is the product Y_i of incoming signs. The joint law of *all 2n named readings* is uniform on the assignments with product +1 in each component of the bipartite graph B joining tail-copy i to head-copy j precisely when i→j. Indeed this is the incidence boundary of the fair edge bits. A spanning tree generates the full even-parity subspace on each component.

Suppose n≥4 and no vertex is a source or sink. Then either B is connected, or its components have orders 2 and 2n−2. In the latter case its isolated edge comes from a unique arc u→v such that every other vertex w satisfies v→w→u. In particular this detects exactly the special two-vertex closure used to turn Hamiltonian paths into cycles. It detects *none* of the internal orientations of those n−2 vertices.

For the classification, name the component of each tail copy ℓ(i) and of each head copy r(i), and encode vertex i as an arrow from r(i) to ℓ(i) between component names, allowing loops. Two distinct vertices' arrows are composable in at least one order, because the tournament contains an arc between those vertices. If there are no loops, fixing one arrow A→B leaves at most one other arrow with tail B and at most one with head A (two nonloops with the same tail or the same head cannot compose). That would give n≤3. Hence a loop of color A exists; all loop colors are A. There is at most one arrow of each nonloop direction at A. Every color must have both kinds of copies (no isolated copies), so if a second color exists these two arrows interchange just A and B. They give u and v. The B component is their single incidence edge and forces u→v; incidence with A forces v→w→u. Conversely this oriented closure gives the isolated edge; the other component is connected: the two stars centered at tail v and head u are joined by any internal edge of the at least two remaining vertices. Consequently the exact number of labelled exceptional tournaments is n(n−1)2^binom(n−2,2), without duplicate descriptions.

If B is connected, even holding the actual vertex names, *every proper subset* of the 2n readings consists of independent fair signs. Only the relation which multiplies all of them survives. If B is split there is one 2-coordinate relation X_u=Y_v and an independent parity relation on the other coordinates. In particular the product law is not a uniform fit to a few moments: all moments in this singleton/complement protocol follow from the same boundary.

## Equality tests across many full cuts

Two distinct masks with equal named outgoing cuts must be nested, since opposite crossed parts would supply an edge present in exactly one mask. Thus each fibre is a chain under inclusion. If A and A∪C are the extremal members of a fibre, with D outside the maximum, equality forces D→C→A. Every member is A∪X where X is one final segment of the ordered strong components of the induced tournament on C. Thus the fibre has one member per boundary of that order. This also specifies the different mask sizes inside each fibre.

For any number of separately biased vertex masks, testing whether all their named cuts coincide only reads the multiset of size sets of these fibres. Indeed, for each fibre and each mask there is a factor given by summing p^|S|(1−p)^(n−|S|) over its sizes. Multiply the factors and sum the fibres. Such equality of all masks can be measured with one independent fair edge bank for each anchor-to-other comparison. It is **not** the same as using just one bank and taking an XOR of three or more cuts.

There is a decomposable six-vertex ambiguity even after combining these equality data, the whole named singleton/complement law, and all the common-bias one-view readings. Reverse lexicographic edges selected by integer masks 145 and 153 of the all-forward labelling on 0,...,5 (edge order 01,02,03,04,05,12,...). Both have scores (1,2,2,3,3,4), connected B, and identical size-fibre profile. Write 234 for a fibre containing one mask of each size 2,3,4. The profiles are
```
{"1":5,"2":12,"3":17,"4":12,"5":5,"12":1,"23":1,"34":1,"45":1,"234":1,"06":1}
```
But Hamilton path counts are 33 and 29. This supplements the existing indecomposable counterexamples with the same nontrivial fibre and proves another exact observer limit. It does not imply that an unrestricted joint observer on full cuts or cleverly named edge probes cannot distinguish them.

Exhaustive finite check: 22968 labelled no-source/no-sink tournaments at orders 4 through 6, of which 2104 have the isolated joined-star edge.
