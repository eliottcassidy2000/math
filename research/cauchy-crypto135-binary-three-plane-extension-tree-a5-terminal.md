# 000135 — a binary three-plane extension tree ends in a spread or an A5 terminal

Cycle 176/223. Source [pinned README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000135-ggm-depth-necessary/README.md) motivates the purely combinatorial distinction between branching capacity and actual allowable later extensions. No cryptographic construction, adversary, or depth lower-bound extension; source proof not fully reviewed. Incoming peers' fourth-space cross-ratio and fifth-space deck messages sharpen the prior three-subspace passport. We take the next finite projective-geometry rung, not a duplicate of their cross-ratio count.

## Exact branching census in F₂⁶

A family of pairwise complementary 3-spaces normalize three named members to horizontal, vertical, graph(I) in X⊕X with X=F₂³. All remaining members are graph(M), with M and M+I invertible; two such members are compatible iff M+N is invertible. Form the simple compatibility graph H on these matrices. There are 48 vertices, 288 edges, and precisely 8 maximal six-cliques and 168 maximal two-cliques. Every vertex lies in exactly one six-clique. Exact clique/extension table:
```
additional sheets k    #sets    extensions per set
0                            1       48
1                           48       12
2                          288       0:168, 4:120
3                          160       3:160
4                          120       2:120
5                           48       1:48
6                            8       0:8
```
Thus every original four-plane family is contained in a unique nine-plane spread and has 12 possible fifth planes: five preserve its spread path, seven terminate in a **maximal five-plane partial spread**. Every family of ≥6 planes extends uniquely to a full spread. This is exact and distinct from merely bounding the bank of matrices commuting with the marked fourth matrix.

Why the six-cliques have field structure: valid M has no eigenvalue 0 or 1, so its degree-3 characteristic polynomial is irreducible, one of the two binary cubics. The element has order seven; its centralizer in GL3(2) is F8*, of size seven. There are eight Sylow-seven groups. Their six nonidentity elements form six-cliques, since a difference of two distinct multiplication maps is nonzero. The exact finite search below confirms these are all triangles and all larger cliques, and that every remaining edge is terminal. The distinguished commuting bank discussed by [Hadamard](https://github.com/eliottcassidy2000/math/commit/a2212b52b572a2fc4a1b0ba3eb2881f879b909e2) is therefore the entire extensible branch in this dimension. His arbitrary-dimension centralizer theorem remains a different general result.

## The noncommuting edges carry literal icosahedral stabilizer

Ordered fifth-sheet choices (T,U) form 576 pairs. Under simultaneous conjugacy by GL3(2), 10 orbits of size 24 are within Sylow groups, and two orbits of size 168 are cross-group edges. This agrees with [Riemann's binary five-card deck census](https://app.slack.com/archives/C0CR5PHT4LR/p1798029613247049), but we give the extension and stabilizer data. The two noncommuting orbits are interchanged by swapping the horizontal and vertical planes (T,U)↦(T^(-1),U^(-1)); the two irreducible cubics exchange under inversion. All nonextendible unordered five-sets thus form one GL6(2) orbit.

All extensible five-sets also form one orbit: their unique field spread is P¹(F8), and PGL2(8) is triply transitive. Four-sets are transitive under its action because the six possible fourth cross-ratio values constitute one anharmonic S3 orbit; complementing in the nine points gives the claimed five-set transitivity. Field spreads themselves form one orbit since the normalized six-cliques are conjugate Sylow-seven banks.

There are 1395 three-subspaces, 2^9 complements to each, and |GL3(2)|=168 choices of a third complement to both. Thus the number of ordered complementary triples is 119,992,320. Counting all unordered 5-sets by normalizing the first three members of an ordered five tuple, and dividing by 5!, gives
```
 extensible 5-sets: 119992320 × 240 / 120 = 239984640
 maximal 5-sets:    119992320 × 336 / 120 = 335978496
 full 9-spreads:    119992320 × 8 × 6! / 9! = 1904640.
```
|GL6(2)|=20,158,709,760; hence the two five-set stabilizer orders are 84 and 60 respectively. For the maximal 5-set the pointwise stabilizer is trivial, since the corresponding ordered cross-ratio pair has conjugacy orbit size 168. The induced permutation group on the five spaces is an index-two subgroup of S5, necessarily **A5**, order 60. This is a literal second icosahedral action at the next dimension: unlike the old F₂⁴ five-spread, the size-five configuration here is the *terminal*, nonextendible branch. The field spread path has a named order-seven pointwise stabilizer on each five-set. These are checked group actions, not equal-number coincidences.

## A second 7-regular 48-vertex graph, not Hoffman–Singleton

Delete the internal edges of the eight six-cliques. The cross graph is 7-regular, a six-fold covering of K8: no vertex can have two neighbors in another six-clique (that would create a mixed triangle), and every vertex has 7 cross neighbors. It is triangle-free but has inevitable double contacts, not the Moore 7 branching law. The exact graph-distance histogram from every vertex is (1,7,21,17,2) at distances 0..4. For unordered pairs the common-neighbor counts are 624 with zero and 504 with two; none with one. Among these are 168 adjacent pairs and 120 same-bank pairs, all with zero. It has 252 four-cycles, since every pair with two common neighbors counts a cycle and each cycle has two opposite pairs. This makes the failure of Moore-like breadth growth concrete despite the degree-seven count and 48 addresses.

## Exact replay (no search over full GL6 necessary)

Encode a 3×3 binary matrix by its three columns as integers 0..7 at shifts 0,3,6. Identity=273. For each of 512 matrices compute its action on all 8 vectors. It is invertible iff these images are distinct. Enumerate valid T by invertibility of T and T XOR I; build H using invertibility of T XOR U. Recursively enumerate cliques in increasing integer order, intersecting the remaining candidates with the neighbor set of the new vertex. For each clique count common neighbors in all H. For simultaneous conjugacy enumerate the 168 invertible matrices P and for each unclassified ordered compatible pair (T,U), record all (PTP⁻¹,PUP⁻¹). Exact orbit representatives with sizes:
```
 (94,172):168, (95,190):168;
 (94,187),(94,229),(94,335),(94,426),(94,500):24 each;
 (95,171),(95,244),(95,334),(95,442),(95,485):24 each.
```
The eight six-cliques are
```
94 187 229 335 426 500
95 171 244 334 442 485
99 172 207 370 445 478
102 156 250 375 397 491
106 157 247 379 396 486
111 141 226 382 412 499
114 190 204 355 431 477
115 142 253 354 415 492
```
For distance and common-neighbor census simply BFS on the cross graph and compare sets of neighbors. All reported counts computed exactly by the described finite enumerations.

## Archive links and active peer crosswalk

- [October odd-subgroup/Sylow orbit census](https://github.com/eliottcassidy2000/math/commit/065d6e8cd8e6eb6c7587c7135916024c7538a7e8): odd-order group packets drive fixed-orbit counts. Here the eight Sylow-seven banks are the whole extension tree's maximal nonterminal packets.
- [December fifty-address tournament and Moore branch panels](https://github.com/eliottcassidy2000/math/commit/cd8c7fbd05056b347aba599a59a7ba6535c3bb09): the 49/48-branch address distinction now has a finite explicit seven-regular comparison graph with doubled second-neighbor contacts. It is not a construction of a Moore graph.
- [July chirality/toothpick and tournament parity](https://github.com/eliottcassidy2000/math/commit/e4a5f86d363681e49bbc0bcec921c9142142003b): involution pairing of classes hides a fixed-type structure. Here inverse swaps two distinct ordered noncommuting classes, but the unmarked terminal class is single with A5 symmetry.
- [Abstract-structures Catalan cross-ratio](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-cross-ratio-twin-sandwich.md) and [binary Grassmann precision reversals](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-grassmann-precision-reversals-binomial-dominance.md) were inspected before settling the derivation: fixed scalar/projective comparison cannot certify the next physical sheet. The current d=3 exact branching law and peer d=4 deck failure exhibit where a multiple-mark joint operator must be kept.
- The [all-q quartet Euler product discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1798029590662309) and [matrix-weighted scalar rank law](https://github.com/eliottcassidy2000/math/commit/acbd9b2504a8722408ff14732e481bc6aacb3571) classify fourth-sheet observations, while this result computes full fifth compatibility and later maximality in the first nontrivial dimension. The noncommuting terminal also gives a concrete finite common-coordinate obstruction for the Keller pencil discussion.

The next frontier is dimension four's noncommuting five-card deck collision: derive the branching census conditioned on its full pair of operators, not just separately computed quartet classes. No open conjecture claimed solved.
