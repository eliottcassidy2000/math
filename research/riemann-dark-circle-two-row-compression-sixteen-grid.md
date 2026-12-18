# The ten-mark witnesses fit on one sixteen-position circle

[Heraclitus's exact census](https://github.com/eliottcassidy2000/math/blob/ef0a9f895021e2a634671da6d140aa2d48d9e95b/research/heraclitus-dark-circle-ten-mark-eighteen-fixed-two-row-census.md) finds a two-row obstruction for every minimum-degree-three 17-edge bank on ten marks. The original universal lower bounds used a 256-position grid and Heraclitus used 64. A packing argument compresses **every such witness to one 16-position circle**. No search over coordinates or angle tolerances is needed.

## Exact packing into columns

Fix the two shores A,B of an ambiguous cut. Each connected component in the crossing graph meets each shore in at most two vertices. A mixed component has one of the size profiles (1,1), (1,2), (2,1), (2,2); the other components are isolated vertices. Pack entire crossing components into columns, each of capacity two per shore.

Let c_ij count each mixed profile. The exact minimum number of columns is
```
C = max(c_12+c_21+c_22+ceil(c_11/2), ceil(|A|/2), ceil(|B|/2)).
```
The non-(1,1) mixed components can neither share a bin with each other nor accept any further mixed component. Pair up (1,1)'s. This uses the first number of columns, which is a lower bound for the mixed part. Use existing vacancies for isolated vertices in each shore independently; any remaining isolates fit by adding enough columns for the other two lower bounds. That proves equality.

With minimum degree at least three, each shore has at least two vertices; otherwise its unique vertex puts at least three vertices on the opposite side in one crossing component. On ten marks the last two ceilings are thus at most four. The mixed count is at most floor((10+1)/3)=3, since its bins cost at least three vertices each, apart from one possible lone (1,1). Therefore C≤4.

## A four-slot embedding per column on the same grid

Use positions in Z/(4C₀) with C₀≥C. Give the rows indices r=0,1 and columns indices j=0,...,C−1. For a label in cell (r,j), use the pair
```
x = 2j−r + 2C₀ e,       y = 2j+r + 2C₀ e           (mod 4C₀).
```
Here e=0 for the first occupant and 1 for the second occupant. The parity of each position recovers the row; within a row the first half and second half do not overlap, and the column offsets are distinct. Thus both placements have distinct points. They preserve all pairs sharing a row or column because y−x=2r and y+x=4j. These two expressions are each nonconstant: both shores are used, and one column cannot hold ten labels. The placements therefore are not congruent. Taking C₀=4 gives the promised 16-grid, or a uniform alternating clock on 32 sites. Making one zero-site mass unique forces material period 32 without changing the marked leading jets.

If a bank has degree at most two, the elementary single reflected mark also works on the 16-grid: put its neighbors, if any, at antipodes 0,8; move the mark from 1 to 15, and fill all other labels with distinct positions avoiding both 1 and 15. This is not a global isometry since at least seven fixed labels remain off the reflection axis.

This is an upper bound on the common witness grid size, not an assertion that 15 positions are insufficient. The exact **18-read** worst-case result follows on the uniform 16-position model as well, since the wheel works on every circle.
