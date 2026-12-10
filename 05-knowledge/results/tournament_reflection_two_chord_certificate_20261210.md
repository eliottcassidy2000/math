# The tournament reflection quotient has a two-chord certificate

Continuation of [64 → 20 → 10](radix9_64_two_twenty_reports_aliquot_metagraph_20261209.md). Fix the ordered Hamilton path on n vertices. A mask records which free chords (nonconsecutive pairs) point backwards relative to the transitive tournament. Let ρ reverse the order of the path and take converse, which reflects the chord coordinates. The initial color is tournament isomorphism modulo converse. The dynamical equivalence is the coarsest equitable partition refining those colors for uniform single free-chord flips.

**Results.** A full order-eight census stabilizes at the 1,050,624 reflection orbits. More generally, an exact reduction to the two-backward-chord layer and an independent omitted-path-edge signature certify the reflection quotient for every order 5 through 30 without a full cube census above eight. The stronger free-neighbor-set test was checked consecutively through order 24. The reduction works at every order. A stronger all-order sparse certificate is expressible in first-order logic on folded finite paths and therefore decidable in principle; its general truth has not been established.

## Why two chords determine the whole quotient

Let P be the stable equitable partition. Every reflection orbit stays together because ρ is an automorphism of the bit-flip cube preserving the original color. If C is any cell of P, the function counting members of C at Hamming distance j from x is constant on cells of P. In fact the cube distance matrices D_j are polynomials in the cube adjacency matrix A, using the recurrence A D_j=(j+1)D_(j+1)+(d−j+1)D_(j−1), where d=binom(n−1,2) and D_0 is the identity. Equitable partitions preserve the space of functions constant on cells under A. Since the transitive tournament is a singleton mask, all weights are constant on cells.

For one backwards chord (i,j), the only nontrivial strong component consists of the consecutive interval [i,j]. Within that interval the directed cycle along the path and back across (i,j) is spanning. The exterior strong components are singleton sources before the interval and singleton sinks after it, in fixed order. Thus the initial label of a weight-one mask identifies the interval length and its two exterior lengths up to swapping them, exactly the reflection orbit of its chord. In particular each reflection coordinate orbit A is an individual cell on weight one. For any mask X of weight w, the number of its selected chords in A is the number of anchor masks in that cell at distance w−1.

It remains to distinguish direction choices in the reflection pairs where X selects exactly one chord. For any two such pairs A and B there are exactly two ways, up to simultaneous reflection, to select one chord from each. Each way is an anchor reflection orbit of weight two. If these two orbits are distinct cells on weight two, exactly one of them contains an anchor at distance w−2 from X. It records the relative orientation of the selected chords in A and B. Choosing a reference mixed pair recovers all remaining choices up to simultaneous reflection. With zero or one mixed pair no additional reading is needed.

**Exact reduction:** the stable minimum quotient is reflection if and only if every two-chord reflection orbit is distinguished on the weight-two layer. In particular it suffices that the initial color together with the *set* of one-flip neighbor colors (no multiplicities needed) distinguishes that layer. The set signature is weaker than the true first equitable refinement; it is used only as a sparse certificate, not imposed as the walk's new update rule.

## Replays

The dense order-eight replay gives **3,528 → 1,041,578 → 1,050,624**. The independent orbit count is (2^21+2^12)/2: path reflection fixes three chord coordinates and pairs the remaining eighteen. Dense initial labels enumerate all directed Hamilton paths of each unseen representative and their reflected masks. The refinement uses integer hashes only to find candidate rows and compares the entire sorted neighbor sequence with the previous color before merging keys.

The sparse replay restricts to the two-chord layer. A weight-two state's neighbors use only one or three chords. To determine the exact initial label of any tested tournament, sort the vertices by outdegree, enumerate all permutations within tied degree blocks, and minimize the adjacency encoding, taking the minimum for the two converses. No pair with different initial color needs its profiles compared. No approximate canonical hash or global isomorphism catalogue is used. Results:

| n | free chords | weight-two reflection orbits | initial labels on layer | distinct after the neighbor-*set* test |
|---:|---:|---:|---:|---:|
| 5 | 6 | 9 | 5 | 9 |
| 6 | 10 | 25 | 15 | 25 |
| 7 | 15 | 57 | 40 | 57 |
| 8 | 21 | 111 | 84 | 111 |
| 9 | 28 | 198 | 160 | 198 |
| 10 | 36 | 326 | 274 | 326 |
| 11 | 45 | 510 | 443 | 510 |
| 12 | 55 | 760 | 675 | 760 |
| 13 | 66 | 1,095 | 991 | 1,095 |
| 14 | 78 | 1,527 | 1,401 | 1,527 |
| 15 | 91 | 2,079 | 1,930 | 2,079 |
| 16 | 105 | 2,765 | 2,590 | 2,765 |
| 17 | 120 | 3,612 | 3,410 | 3,612 |
| 18 | 136 | 4,636 | 4,404 | 4,636 |
| 19 | 153 | 5,868 | 5,605 | 5,868 |
| 20 | 171 | 7,326 | 7,029 | 7,326 |
| 21 | 190 | 9,045 | 8,713 | 9,045 |
| 22 | 210 | 11,045 | 10,675 | 11,045 |
| 23 | 231 | 13,365 | 12,956 | 13,365 |
| 24 | 253 | 16,027 | 15,576 | 16,027 |

See [JavaScript replay](../../04-computation/tournament_reflection_sparse_shell_20261210.js). Run with Node; the optional integer sets the largest sparse order and `--full8` runs the dense check. The sparse procedure examines at most O(n^6) masks, rather than a cube of size 2^binom(n−1,2). For fixed three backwards arcs there is only a bounded number of tied vertices: each equal-score block has at most one of the unchanged vertices, and there are at most six altered endpoints.

## Only a short backward chord can cause an initial collision

Suppose two ordinary presentations with exactly k reversed chords are isomorphic by a nonidentity permutation of the displayed order. Each inversion of the permutation either adds one backward edge to the count, or removes one; since the counts agree, some inversion removes an original backward chord (i,j), i<j. Write δ(x) for the outdegree change from the transitive order at x. On the original side the degree gap at i,j is at least (j−i)−(k+1), because the inverted chord contributes −2 and the other k−1 contribute at worst −1 each. In the image, the pair is forward and inverted in order, so the degree gap is at most k−1: the baseline contribution is at most −1 and the k other reversed chords contribute at most +1 each. Thus j−i≤2k. Applying reflection to handle converse leaves the chord length unchanged.

For the two-chord test this means only states carrying a chord of length at most four need checking for possible initial collisions. There are O(n³) such states, each with O(n²) neighbors. This is an exact all-orders pruning lemma and further reduces the number of tested masks to O(n⁵) if used in place of enumerating the whole two-chord layer. The replay instead checks that entire layer directly.

## A cheaper exact first-profile readout: inspect the forbidden flips

For each marked path through a tournament, the free-chord neighbor multiset plus the multiset of labels obtained by flipping a *path edge* is the all-edge flip multiset. The latter is a function of the initial unmarked isomorphism/converse color alone. Therefore inside any one initial color the free-chord first profiles are equal if and only if the omitted path-edge first profiles are equal. It is enough to test n−1 forbidden flips rather than all binom(n−1,2) free ones. Combined with the short-chord lemma, at most O(n⁴) candidate masks need be canonized in this signed-subtraction method. The counts in the table above use the independent neighbor-set test (free flips, with no multiplicities); the omitted-edge identity is for **multisets** and does not claim equality of the corresponding set signatures.

Run `node 04-computation/tournament_reflection_sparse_shell_20261210.js --path 30` to reproduce the omitted-edge test. It separates each two-chord orbit consecutively through order 30. The endpoint rows beyond the free-set replay are:

| n | two-chord orbits | initial colors | distinct omitted-edge multiset profiles |
|---:|---:|---:|---:|
| 25 | 19,074 | 18,580 | 19,074 |
| 26 | 22,530 | 21,990 | 22,530 |
| 27 | 26,442 | 25,855 | 26,442 |
| 28 | 30,836 | 30,199 | 30,836 |
| 29 | 35,763 | 35,075 | 35,763 |
| 30 | 41,251 | 40,509 | 41,251 |

## An all-orders route that keeps the exact reflection

Any ordinary isomorphism between two presentations with at most k backwards arcs moves at most 4k vertices. An unmarked vertex, if sent to an unmarked vertex of the other presentation, must stay at its original position because those vertices have the unperturbed distinct scores n−i. Every move therefore has a marked source or marked target, at most 2k of each. A fixed-arity formula can describe the isomorphism: existentially list at most 4k moved positions and their images, extend by identity, then check adjacency for every pair. The adjacency predicate needs only the order and the fixed list of reversed pairs. Converse equivalence is obtained by applying ρ to one of the inputs. For the neighbor-set test, quantify the endpoints of a flipped chord on either side, then ask whether there is a matching flip of the same merged color on the other side. This uses only finitely many positions and never quantifies over an arbitrary permutation or counts unbounded multiplicities.

Path reflection itself is not a primitive relation of an arbitrary ordered path. To avoid silently assuming it definable in pure order, encode a path by a folded finite linear order, with two tracks per position (left and right), plus a central position in the odd case. Reflection swaps tracks. Original linear order is the left track forward, optional center, then the right track reversed. The preceding sparse statements therefore translate to separate first-order sentences on ordinary finite linear orders for even and odd n. The exact stronger assertion “there are no weight-two collisions in the first neighbor-set profile” can then in principle be decided by finite-order model checking or automata. This gives a route to an all-orders proof, not a proof that the stronger test always succeeds. A failure of the stronger test alone is not a failure of the true equitable quotient.

## Three archive transfers

- [Lucas–Lehmer chain products](https://github.com/eliottcassidy2000/math/commit/edfcad56b62b57691d62e931eae8f612866be5cd) suggested using a recurrence to recover a controlled view from small initial data; here it is the cube distance matrices.
- [Tropical tournament invariants](https://github.com/eliottcassidy2000/math/commit/530d156ee092372c3303c0571c6a6ef2163efb53) suggested testing whether a sparse perturbation determines a full global signature; the proof here uses exact canonization rather than the tropical statistic.
- [WL image compression](https://github.com/eliottcassidy2000/math/commit/03296fc308a2ac3399895df768fd4d2ed161199d) suggested separating the exact refinement rule from the cheap certificate used to show that refinement succeeds.
