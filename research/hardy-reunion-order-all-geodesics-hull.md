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

## Preserve every order geodesic, then add comparison-majority tournaments

[Hadamard's direct majority completion](https://github.com/eliottcassidy2000/math/blob/ef8d37d9506a2a96de6275bf7b0a8246397347d1/research/hadamard-gold32-minimal-comparison-median-completion.md) grows the 42-order register to 70 tournaments. Requiring every order geodesic **first**, then closing under comparisonwise majority, gives **176** core tournaments (352 with the free tail). The resulting cube-subgraph is the Cartesian product of a 4-cube and a 3-cube glued to a 2-cube at one vertex.

Proof: in a Boolean register, the majority closure is specified by its permissible unary and binary projections. Necessity is immediate because every binary relation is majority-closed: given any majority of three binary pairs, at least one of the three pairs equals that majority. For sufficiency, induct on the size of the coordinate set on which a desired pattern should be realized. All one- and two-coordinate patterns are supplied. For k≥3 choose three words that realize all but one of three distinct coordinates, then take their majority: every coordinate was respected by at least two words.

In the 72 orders here, let C={a,c,d} and E={e,f}; the fixed arrows point C→E. The nine variable comparisons are three inside C, one inside E, and the five involving b. Two variable orientations extend to an allowed order iff together with the fixed arrows they contain no directed cycle. The only possible obstructing cycle with at most two variable arrows is b→c_i→e_j→b, with c_i∈C and e_j∈E: a cycle must involve b if it crosses the fixed C→E cut, and within either C or E there cannot be a cycle with at most two variable arrows. Consequently in the majority completion the four internal comparison bits are entirely free. For b, either it precedes *some* member of C and must precede all E (seven patterns), or all C precede b and the two E comparisons are arbitrary (four patterns). This gives 16·(7+4)=176. The options at b form a 3-cube and a 2-cube meeting only where all C precede b and b precedes all E. Tail orientation is independent. This is a different completion from both the order-convex hull and the direct majority closure of the sparse register.

[Shannon](https://github.com/eliottcassidy2000/math/blob/eda028f433d17d6767085170a10043a06cda4af1/research/shannon-gold32-median-convex-tournament-closures.md) independently obtains the two closure sizes and a general pairwise-compatibility theorem. [Weil](https://github.com/eliottcassidy2000/math/blob/aa775b8eecba14e4222788a9f343c8556d817361/research/weil-elliptic-gold32-convex-hull-and-geodesic-retention.md) independently obtains the 72-order hull and gives shortest-path counts. The single antipodal interval and the glued-cubes product give complementary structural descriptions.

**Metric of the combined completion.** In the glued pair of cubes, write d for distance to the common vertex. The eccentricity is max(3,d+2) on the 3-cube and max(2,d+3) on the 2-cube, since between cubes all routes go through the common vertex. Thus eccentricities 3,4,5 occur 4,5,2 times. Cartesian distance adds the free 4-cube distance, giving core eccentricities **7,8,9** with counts **64,80,32**, respectively. With the free tail the eccentricities are **8,9,10** and the counts double. The sparse register and the all-order geodesic hull preserve certain distances, but this median completion also supplies a new center and eccentricity distribution for the completed object.
