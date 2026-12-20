# Reconfiguring equal-price elliptic optima without leaving the optimum

Kaczynski's [pair distance law](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md) has no gaps, but pair support does not decide whether one can *walk* between arbitrary optima in short steps. At equal doubling/tripling prices use the same exact Frobenius, translation subgroup H, labeled vertices and normalized physical arc distance (dividing by |H|). Put edges between distinct optimum orientations at distance ≤b. The exact connectivity thresholds, in order H=G,C31,C5,1, are **3,120,120,120**, even after identifying global reversal.

## Two identical move graphs with different pair-distance histograms

The interval factor P and signed-cycle factor Q each have 60 states and cost three normalized units per bit. Their one-bit move graphs are each a doubled 20-cycle with every parallel edge subdivided once. For P, vertices of degree four are the length-ten intervals; adjacent starts on the core cycle have common length-nine intersection and length-eleven union. These are all moves.

For Q use the 400-candidate construction in [the signed-cycle proof](https://github.com/eliottcassidy2000/math/blob/fba8ead681dcb0e62203250ec4be984eaf179474/research/elliptic-level11-weighted-optimal-orientation-degeneracy.md), retaining the 60 words with tripling defect two. Join XOR-popcount-one pairs. Among the 1,770 unordered comparisons there are 80 such pairs. The twenty degree-four words in core cyclic order (unsigned 20-bit integers) are:
```
555550,30750,96350,129150,125050,123000,385400,516600,500200,492000,
493025,1017825,952225,919425,923525,925575,663175,531975,548375,556575
```
Every consecutive pair, including wraparound, has two shared degree-two neighbors. The 40 neighbors so found are distinct and exhaust the other words; the 80 edges they use exhaust the count above. Complement acts as the half-turn on both cores, and pairs the attached parallel paths over opposite core edges. The move graphs are therefore isomorphic even respecting reversal, though P and Q have different ambient Hamming laws (for example P has 20 ordered pairs at distance 20 but Q has 60).

## Factor rule

Use Kaczynski's factor decomposition, now as a product of state spaces with additive distances, not just a convolution. A bit of weight w or a P/Q factor of weight three is frozen below that weight; distinct states within it have distance at least that weight. Once admitted it is connected by moves confined to that factor. Consequently the components are indexed exactly by the tuple of frozen states. Up to global reversal, divide the component count by two if any factor is frozen (none has a self-complementary state), and otherwise the count stays one. In the full-translation case the highest threshold is 3; in each proper relaxation at least two independent weight-120 bits survive. So even modulo reversal they cannot all communicate below 120 (their relative sign is invariant). At 120 all factors are connected. In physical arcs, multiply the cutoff by |H| before comparing different symmetry assumptions.

This concerns paths through optima of a marked finite model on level-11 curve points, not unmarked isomorphism classes or BSD. The 20-cycle also clarifies why different distance histograms need not lead to different reconfiguration graphs.
