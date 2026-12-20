# Symmetries and read budgets of the equal-price elliptic tournament sectors

[The signed isometry](https://github.com/eliottcassidy2000/math/blob/a5a2b06929842cd2419a0441f57652275693e372/research/gauss-elliptic-level11-interval-corner-isometry.md) between the 60 interval words and the 60 pure-five corner words transports the [sharp fixed and adaptive interval budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/14f9892b412dea40594d0e498ac175c1a1974507/concepts/exact-vs-noisy-traces/elliptic-tournament-interval-arc-query-budget.md). Thus both need 20 fixed reads, but 7 adaptive reads. Read costs count individual physical arcs; in this model an arc reads one known signed coordinate, and every active coordinate is exposed by an arc. No joint XOR queries, noise, or quotient by simultaneous reversal are allowed.

## Joint labeled budgets

Combine the independent sectors of the [pairwise arc geometry](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md). The seven unrestricted bits in the baseline are always present. C31 contributes 20 more unrestricted bits and four further independent bits; C5 contributes 30 further independent bits and one copy of the 60-word corner. The trivial group contributes 20+111 unrestricted extra bits and the corner. Hence:

| Translation symmetry | Free bits | 60-word factors | Fixed | Adaptive |
|---|---:|---:|---:|---:|
| G | 7 | 1 | 27 | 14 |
| C31 | 31 | 1 | 51 | 38 |
| C5 | 37 | 2 | 77 | 51 |
| Trivial | 138 | 2 | 178 | 152 |

For fixed queries, each factor's restriction must be injective. For adaptive queries, let d(A) be the optimal worst-case remaining depth on surviving words A. For any informative query an adversary can retain a child of depth at least d(A)-1, by the decision-tree recursion. The surviving total state is a Cartesian product throughout, and each query changes at most one factor, so the sum of the individual depths falls by at most one. Sequential optimal trees attain this sum. Constant or redundant arc reads cannot improve either budget.

## How many signed coordinate identifications are there?

The interval sector is the collection of cyclic intervals of lengths 9, 10, 11 in a circle of 20 named sites. Its ambient signed-coordinate stabilizer has order 40960 = 40·2^10. The order is the same for the corner by conjugation; there are exactly 40960 signed-coordinate identifications between the two sectors.

Proof. In the induced single-bit move graph, length-ten vertices have degree four; the other vertices have degree two. Any two consecutive length-ten intervals are connected by two distinct paths of length two, via their union and intersection. There are no other paths of length two between distinct length-ten vertices: changing the start by at least two sites in both directions changes at least four bits. Hence every signed isometry induces an element of the dihedral group of the 20-cycle of length-ten vertices, and circle rotations and reflections lift all 40 elements.

If the isometry fixes all length-ten vertices, it preserves each of the ten unordered coordinate pairs {i,i+10}: these are exactly the two-bit differences across consecutive length-ten vertices. Each pair can be swapped or not, independently. For any choice there is a unique XOR mask making one chosen length-ten word fixed. It then fixes all length-ten words by the consecutive difference rule and preserves the other 40, which are exactly the two intermediate cube vertices in each diamond. This proves the kernel count and the order. This is an ambient binary symmetry group, not a symmetry group of the marked curve or its named doubling/tripling constraints.
