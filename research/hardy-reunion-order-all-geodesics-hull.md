# A single interval gives the full convex hull of the reunion orders

The [minimal bridge register](https://github.com/eliottcassidy2000/math/blob/a6884d2b0b5cd0805273769d138170e8b6f134da/research/elliptic-gold32-minimal-geodesic-bridge-register.md) keeps one shortest path between each pair of optimal orders with 84, 42, 42 orders. Keeping **every ambient shortest path** is strictly more expensive. The exact ambient geodesically convex hulls contain **144, 72, 72** orders, and each is already the interval between a single pair of optimal orders. In particular, 60, 30, 30 extra orders are needed beyond the sparse bridge graph to retain all geodesics.

This calculation uses only the two [certified block schedules](https://github.com/eliottcassidy2000/math/blob/6ca3e5f5b7420a0e850b9a70532306adf28bdcee/research/elliptic-gold32-reunion-orders-cubes-and-hexagons.md), not the arithmetic used to find the schedules. Write the core names a,b,c,d,e,f for 340,543,1564,782,603,1865. The small schedule is [a,b][c][d][e,f]; the large one is [a,c,d][b,e,f]. In either case all tail elements follow all six core names.

## Convex hull and its antipodes

Adjacent-swap distance in the full permutation graph equals the number of differing pair comparisons. An order belongs to the interval between s and t exactly when it agrees with every comparison on which s and t agree. This follows by checking the indicator contribution of each comparison to the triangle inequality. The condition is also sufficient because arbitrary permutations can be sorted by adjacent swaps in exactly their inversion distance.

Both schedules satisfy a,c,d < e,f, and put the tail last. These constraints cut out a convex set: if endpoints agree on a comparison, a geodesic cannot change it. The small order **b a c d e f** and the large order **d c a f e b** agree on exactly those six core comparisons and reverse every other core comparison. Give them opposite tail orders when the tail has two labels. Their interval consists of every order in the convex set, proving equality already after one interval. Rearrange a,c,d freely; rearrange e,f freely; insert b into any of six slots. That counts 3!·2!·6=72 before multiplying by the tail factorial. The antipodal distance is 9 without the two-element tail and 10 with it, so this comparison also exhibits the diameter.

## Which omitted orders lie farthest from the bridge graph?

In each core chart, the distance-to-register layer counts at distances 0,1,2,3 are 42,16,12,2. The farthest orders are exactly **b d c a [e,f]**. One can obtain the row counts from six permutations of a,c,d and six insertion slots for b; the table counts both orientations of e,f.

| Number of core labels before b | d=0 | d=1 | d=2 | d=3 |
|---:|---:|---:|---:|---:|
| 0 | 2 | 4 | 4 | 2 |
| 1 | 2 | 2 | 8 | 0 |
| 2 | 2 | 10 | 0 | 0 |
| 3,4,5 combined | 36 | 0 | 0 | 0 |

Replay: take the minimum Kendall distance to the two block schedules and the bridge **a c b d [e,f]**. Each of the six insertion slots contains exactly 12 core orders. For the 55 chart multiply every layer by two: any vertex may choose the matching tail orientation at no extra distance. The bridge register is isometric but not ambient-convex. This is a distinction about the order graph, not an arithmetic conclusion.
