# Exact faulty-read budgets for the named Latin packet carrier

The [named twelve-packet decoder](https://github.com/eliottcassidy2000/math/blob/ad4daa00944acf2dc369c8bdba710fb8174da74f/research/moore57-six-star-physical-parity-alias-first-at-twelve.md) distinguishes orientations in the local six-star model. Here the reads are fixed, **distinct pooled grid entries reduced to their parity**, after subtracting the fixed outside contribution. They recover directions up to simultaneous reversal, as parity must. This is different from the [absolute double-eight-cycle typed budget](https://github.com/eliottcassidy2000/math/blob/330124685f164dfd991c77306108fbe04b08b841/research/moore57-double-c8-noisy-typed-contact-exact-tariff.md) or faults at raw physical edges.

Put d=2e+s+1 for e erroneous readings and s marked erasures.

| Named carrier | Exact minimum number of parity readings |
|---|---:|
| 12 or 14 exceptional anchors, with b equal to that number | ceil(3d/2), for 1≤d≤8b |
| 16 exceptional anchors | 5 if d=1; 3d for 2≤d≤64 |

Beyond those ranges the full bank has insufficient distance. For one wrong answer and no erasure the two cases require five and nine reads, respectively. An independent signed orientation mark is needed if the global reversal itself is in question.

## Reduce to cuts, with exact capacities

At an exceptional anchor a pooled parity reports the XOR of the two transfer bits, up to a known constant from the choice of left stars. If both stars are in the same bundle, that report is constant, as are all reports at nonexceptional anchors. Thus selected informative cells give a multigraph on the free bits. Flipping a nontrivial proper subset of bits changes exactly the readings on its cut. The minimum cut must be at least d, and that condition suffices: two candidate bit assignments up to a common flip then differ in more than 2e+s read positions. Conversely a smaller cut gives two indistinguishable transcripts after distributing errors and erasures across the changed reports.

In the 12- and 14-anchor cases there is one free bit per bundle. Each logical edge between bundles is available as 4b distinct queries, because at each exceptional anchor there are four ways to choose the two endpoints among the two stars per bundle. The graph is a triangle. Its three pairwise sums of edge multiplicities must all be at least d. The lower bound ceil(3d/2) is reached by equal multiplicities for even d or by (floor(d/2),ceil(d/2),ceil(d/2)) for odd d.

In the full 16-anchor case there are two free bits per bundle. The graph of available comparisons is K_(2,2,2), with sixteen distinct queries per edge: a fixed pair of components supplies two packets on each side, all four pairs occur exactly once in the Latin table, and each gives four choices of left stars. Therefore the largest possible cut threshold is 64, the degree of the fully used graph.

## Sharp full-table construction

Connectivity needs five edges if d=1. For d≥2 every vertex has degree at least d, so at least 3d edges are needed. Write d=4q+r, with 0≤r<4. Use q whole copies of K_(2,2,2), plus one of these subsets of another copy:
* r=0: nothing.
* r=1: a perfect matching. Here q≥1; every nonsingleton cut in a single K_(2,2,2) has at least six edges, and 6q≥4q+1. The singleton cuts have size 4q+1.
* r=2: a Hamiltonian cycle, with minimum cut two.
* r=3: a triangular prism, with minimum cut three. Use two triangles with one vertex in each bundle and match them by a cyclic shift of the bundle labels.

The minimum cuts add as lower bounds when edges are superposed, except for r=1 which was checked separately. Every construction has 3d edges, and none uses a logical edge more than sixteen times when d≤64. It can therefore be realized by distinct named pooled entries. This proves optimality in this measurement model, not a physical Moore completion or an edge-flip noise bound.
