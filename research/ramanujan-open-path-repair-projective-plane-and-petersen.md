# Sharp noisy open-path repair on the handle and crosscap

**Result.** With trusted shortest-cycle perimeters and one arbitrary wrong supplemental reading, a fixed bank of simple paths of length two or three needs exactly (3v) queries on the incidence graph of any projective plane with (v=q^2+q+1) points ((q\ge2)). Exactly three length-three paths suffice, and three are necessary; the total path-length budget (6v+3) is sharp. Heawood therefore needs 21 paths of total length 45. Petersen needs exactly 15 paths, all of length two, of total length 30. Heawood also admits an adaptive short-path repair in 18 reads, optimal among protocols that read a Hamilton endpoint cycle first. Individual flags are not among the allowed queries here. The claim is reconstruction over every modulus and, given true perimeters, exact reconstruction in any additive abelian coefficient group; the fault budget applies only to the supplemental paths.

## The two invariants of a path

Use [Littlewood’s all-orders kernel theorem](https://github.com/eliottcassidy2000/math/blob/03928eb409a7a367adb29ba213ae0f5994d6b462/research/littlewood-projective-plane-hexagon-saturation-all-orders.md), extending [Heraclitus’s Heawood phase split](https://github.com/eliottcassidy2000/math/blob/ed481d40dc57358a52904944bdf9135f047c7a03/research/heraclitus-heawood-hexagon-integral-saturation-cut-and-constant.md). A difference invisible to hexagons has edge value (c+t_u+t_w), with (3c=0) and (2t_u=0). A path of length ℓ reads ℓc+t_a+t_b: its interior labels occur twice and cancel. Binary and ternary parts cannot cancel each other. Thus after discarding any two probes (the distance-three criterion for correcting one wrong symbol), the graph of endpoints must still be connected and some probe must have length nonzero mod 3. In particular, no closed-cycle additions can read the binary part, whatever their lengths.

Every endpoint cut must contain at least three queried paths. Singletons give at least (3v) queries by the degree sum. The point/line cut gives at least three odd-length paths, necessarily of length three, so the total length is at least (6v+3). These lower bounds also apply to detection of an unknown phase, since any all-zero bank transcript must be distinguished from a different phase with at most one wrong reading in each transcript.

## All-order attaining bank

Every pair on the same shore is linked by a length-two path. Every nonincident point-line pair is linked by a length-three path, by choosing any point on the terminal line and then the unique line through it and the initial point. The endpoint graph is built from two copies of a cubic 3-edge-connected graph with (v+1) vertices, deleting one vertex from each and matching the three dangling positions. A prism on two ((v+1)/2)-cycles works: if a cut splits both cycles it crosses at least four cycle edges, if it splits one it crosses at least two cycle edges and a rung, and if it splits neither it crosses all the rungs. In the joined graph, if a cut splits just one copy, contract the unsplit copy to restore the deleted vertex and inherit the original cut bound. If it splits both copies, within each it must cross at least two edges: with (t) of the three dangling positions on one side, restoring the deleted vertex on each side gives the bounds (3-t) and (t); their maximum is at least two. If it splits neither, the three matching edges suffice.

For (q\ge3), assign the three positions on the point shore to three collinear points, and on the line shore to three distinct lines avoiding all three. There are (v-(1+3q)=q(q-2)\ge3) such lines. For (q=2), in the difference-set model (P_i\sim L_{i+d}), (d\in\{0,1,3\}\pmod7), use matches ((P_0,L_2),(P_1,L_0),(P_2,L_4)). All other positions inside a shore can be labeled arbitrarily. Exactly three paths have length three and (3v-3\ge3) have length two, so two losses never destroy the ternary reading.

## Petersen: the length-two bank

Use the [Petersen perimeter lattice computation](https://github.com/eliottcassidy2000/math/blob/ed8b33591407fb429bf2c09a7accaa7a80a1ebe0/research/heawood-petersen-integral-perimeter-lattices.md): mod 2 the pentagons leave the cut space; at every odd prime they leave precisely the color-constant assignments with sum of the five constants zero. Colors are the omitted symbols in the two-subset model. The same singleton-cut bound needs at least 15 supplemental paths.

Number two-subsets of 0,…,4 in lexicographic order from 0. Set the endpoint cycle order to `0, 4, 8, 1, 2, 3, 6, 9, 7, 5`, and add five opposite-position chords. Every prescribed endpoint pair intersects as two-subsets, so its unique common neighbor in the Petersen graph gives a length-two path. The endpoint graph is cubic and 3-edge-connected: a cut of size at most two would have to split only two cycle edges, making one shore a contiguous interval of at most five cycle sites. Such an interval contains no full opposite pair, so a chord must cross. This disposes of the mod-2 kernel after deleting any two probes.

Each path sums two different edge colors. The table below contains every unordered color pair, so deleting two probes leaves at least the edges of (K_5) minus two. This graph is connected and nonbipartite (disconnecting it costs at least four edges; making it bipartite also costs at least four, since a cut in (K_5) has at most six edges). Over odd characteristic the equations (z_i+z_j=0) on these pairs force all five (z_i=0). Thus the cycle and remaining path rows span the full lattice modulo every prime; the row lattice is ℤ^E and recovers over any additive abelian group. The same lattice interpretation also applies to the all-order plane bank.

```text
endpoint A, endpoint B, intermediate vertex, sorted pair of colors
0 4 9 0 2
4 8 2 1 4
8 1 5 0 4
1 2 6 2 3
2 3 4 3 4
3 6 7 0 1
6 9 1 1 3
9 7 0 2 4
7 5 3 1 2
5 0 8 0 3
0 3 7 1 4
4 6 2 2 4
8 9 0 2 3
1 7 6 0 3
2 5 8 0 1
```

## Heawood adaptive refinement

[Hardy’s physical-edge protocol](https://github.com/eliottcassidy2000/math/blob/c3d9dd1c6c7c1713468f537c01aa00328af38cec/research/hardy-heawood-hexagon-phase-noisy-edge-calibration.md) uses a 14-cycle and five further tests. The same parity test on the *endpoint graph* has richer interval probes. Number points 0,…,6 and lines 7,…,13 as above. Use endpoint cycle order `0, 1, 2, 3, 4, 5, 6, 8, 7, 10, 11, 12, 13, 9`. Among the 14 paths twelve have length two, so majority recovers the ternary digit. If the measured binary cycle parity is odd, exactly one binary error has been spent on the cycle. A new path between positions (i<j) tests whether the bad edge is indexed in ([i,j)), with edge (i) leaving position (i) on the ordered cycle. Every probe below is an allowed path; write nodes as `[test, yes child, no child]`, leaves as the zero-based bad-edge position:
```text
[[0,6],[[0,2],[[1,3],1,0],[[0,4],[[0,3],2,3],[[0,5],4,5]]],[[0,10],[[1,8],[[2,7],6,7],[[1,9],8,9]],[[0,12],[[0,11],10,11],[[3,13],12,13]]]]
```
After an odd transcript any of the 14 edges could be the bad one, and each noise-free supplemental answer has only one bit of new information because the ternary part is now known. The four additional reads are thus optimal **after a Hamilton endpoint cycle**; the overall adaptive minimum is not claimed. For noiseless and single-erasure Heawood one can use a spanning path from that cycle and the whole cycle, attaining 13 and 14 respectively.

## Checks, provenance and scope

Fixed Heawood witness paths in actual vertex order:
`[[0,10,3],[0,7,4],[1,11,3],[1,8,5],[3,13,6],[2,12,4],[2,12,5],[4,7,6],[5,13,6],[9,1,8],[9,2,10],[7,0,8],[7,4,12],[8,5,13],[11,3,10],[11,4,12],[10,3,13],[12,5,13],[0,7,6,9],[1,8,0,7],[2,9,1,11]]`.
Direct enumeration found minimum endpoint cut 3 on both witnesses and reproduced full rank over 2,3,5,7 after every pair of supplemental erasures (840 Heawood and 420 Petersen rank tests). The all-prime proof is by endpoint and color graphs, not those checked primes.

The older [October triangle-group synthesis](https://github.com/eliottcassidy2000/math/commit/e458b68aa2da9debe808201e2a51c219f5247808) places Petersen and Heawood in the crosscap/handle atlas; [Kennard–Wiemeler–Wilking, Theorem B and Lemma 2.9](https://arxiv.org/pdf/2212.08152), use Heawood’s hexagons for weighted systole and exploit short arcs as geometric probes. Here the invariant of a short arc is different: its **endpoints** carry binary information while its **length** or **color pair** carries odd-prime information. This mirrors the [Gilbreath first-hit readout distinction](https://github.com/eliottcassidy2000/math/blob/92734bca1c1fd0e1fb6198c0cbf56c5fd1221778/research/ramanujan-gilbreath-optimal-reflected-mask-two-metric-distance.md): a reading’s distance and its physical support are different objects. It is a design principle for side measurements, not new control of the actual prime-gap wall, or of the sign cancellation needed for the Hardy–Littlewood triangle deficit.
