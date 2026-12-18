# Exact Fano-line shortfall at every defect budget

The [coalition packing formula](https://github.com/eliottcassidy2000/abstract-structures/blob/e50e6baa42ab2fe11dd8d201c51b10c030b16cbc/abstract-concepts/singleton-sparse-join-hypergraph-exact-deficit.md) reduces the sharp shortfall to M(a)−a for a=floor(d/2), where M(a) maximizes the sum of nonnegative integral marks on the seven points with each installed coalition of marks summing to at most a. For the seven Fano lines the exact values, for j≥0, are
```
M(3j)=7j,  M(3j+1)=7j+1,  M(3j+2)=7j+4.
```
Hence the worst shortfall is 4j, 4j, 4j+2 in those three cases. The same four-probe-per-block extremizers from the coalition theorem apply.

Every point belongs to three lines, so M(a)≤floor(7a/3). At a=3j, mark every point j. At a=3j+2, add one to each point of the complement of any line: that four-point set meets every line in at most two. At a=3j+1, adding one at one point establishes the stated lower bound. To exclude the only higher possibility 7j+2, notice its total line slack would be 7a−3(7j+2)=1. Exactly one line then has sum a−1 and all others have sum a. For a point v, summing the three lines through it counts every other point once and v three times, so it equals total point weight plus 2x_v. Points on and off the single low line give sums differing by one, an impossibility because they must all have the same parity. This is the entire integrality correction, not an asymptotic bound.

The complementary Fano 4-point blocks and the Fano 3-line tests have distinct roles here: the latter bound each support, while the former realize a saturated surplus of four marks. The argument is about the abstract repeatable-probe coalition verifier, not actual Rule 30 tape recovery.
