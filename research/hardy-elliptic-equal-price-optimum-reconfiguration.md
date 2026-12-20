# Reconfiguring equal-price elliptic optima without leaving the optimum

Kaczynski's [pair distance law](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md) has no gaps, but pair support does not decide whether one can *walk* between arbitrary optima in short steps. At equal doubling/tripling prices use the same exact Frobenius, translation subgroup H, labeled vertices and normalized physical arc distance (dividing by |H|). Put edges between distinct optimum orientations at distance ≤b. The exact connectivity thresholds, in order H=G,C31,C5,1, are **3,120,120,120**, even after identifying global reversal.

## A signed coordinate permutation identifies the two 60-word factors

The interval factor P and signed-cycle factor Q each have 60 states and cost three normalized units per bit. Their one-bit move graphs are each a doubled 20-cycle with every parallel edge subdivided once. For P, vertices of degree four are the length-ten intervals; adjacent starts on the core cycle have common length-nine intersection and length-eleven union. These are all moves.

For Q use the 400-candidate construction in [the signed-cycle proof](https://github.com/eliottcassidy2000/math/blob/fba8ead681dcb0e62203250ec4be984eaf179474/research/elliptic-level11-weighted-optimal-orientation-degeneracy.md), retaining the 60 words with tripling defect two. Join XOR-popcount-one pairs. Among the 1,770 unordered comparisons there are 80 such pairs. The twenty degree-four words in core cyclic order (unsigned 20-bit integers) are:
```
555550,30750,96350,129150,125050,123000,385400,516600,500200,492000,
493025,1017825,952225,919425,923525,925575,663175,531975,548375,556575
```
Every consecutive pair, including wraparound, has two shared degree-two neighbors. The 40 neighbors so found are distinct and exhaust the other words; the 80 edges they use exhaust the count above. Complement acts as the half-turn on both cores, and pairs the attached parallel paths over opposite core edges. In fact their ambient Hamming laws coincide. For a binary word w with positions numbered 0 through 19, send its position i to position π(i) and then XOR with 555489, where
```
π=(9,6,5,2,1,8,7,4,3,0,19,16,15,12,11,18,17,14,13,10).
```
The interval of length ten starting at zero maps to the first core word above. Consecutive length-ten starts flip positions i and i+10 (indices cyclically mod 20); the mapped coordinate pairs are precisely the successive XOR supports in the displayed core, repeated after ten steps. Each intermediate vertex is one of the two one-bit flips of the first endpoint. Thus this map carries every interval word onto one of the 60 distinct corner words, and commutes with complement. Directly checking the 60 applications yields 60 distinct matches. This strengthens [Euler's variance match](https://github.com/eliottcassidy2000/math/blob/08a00de9fc371927db32f91cce419efc14bc95cc/research/euler-elliptic-optimal-distance-exact-moments.md): in these unweighted twenty-coordinate units the entire pair-distance polynomials are equal. It also transfers [Cauchy's shortest-move detours](https://github.com/eliottcassidy2000/math/blob/7b539e8672e5e311c9bfa4f3479c811f7db8d51e/research/cauchy-elliptic-optimal-interval-reconfiguration.md) to the corner. The map does not claim to intertwine the underlying arithmetic doubling/tripling operators.

## Factor rule

Use Kaczynski's factor decomposition, now as a product of state spaces with additive distances, not just a convolution. A bit of weight w or a P/Q factor of weight three is frozen below that weight; distinct states within it have distance at least that weight. Once admitted it is connected by moves confined to that factor. Consequently the components are indexed exactly by the tuple of frozen states. Up to global reversal, divide the component count by two if any factor is frozen (none has a self-complementary state), and otherwise the count stays one. In the full-translation case the highest threshold is 3; in each proper relaxation at least two independent weight-120 bits survive. So even modulo reversal they cannot all communicate below 120 (their relative sign is invariant). At 120 all factors are connected. In physical arcs, multiply the cutoff by |H| before comparing different symmetry assumptions.

This extends [Neményi's full-translation threshold](https://github.com/eliottcassidy2000/math/blob/4fc082f66ebed3b7e4f9014e6fe567f4c513e472/research/nemenyi-elliptic-level11-optimum-local-move-graph.md) across the three relaxed symmetry levels. It concerns paths through optima of a marked finite model on level-11 curve points, not unmarked isomorphism classes or BSD.
