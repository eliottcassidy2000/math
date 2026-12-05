# The two staircases, the 36-cell forest transfer, and the five-rank basis

[Replay](staircase-forest-replay.mjs) · [Previous mixed simplex proof](MIXED-SIMPLEX-BASES.md) · [Previous rank-36 scan](HEXAGONAL-RANK36-MATCHING.md) · [Ternary port arrays](THREE-PLUS-ONE-PORTS.md).

## 1. The Young-diagram equality is an encoding

Write T_s=s(s+1)/2 and S_d(j)=binom(j+d−1,d), including S_d(0)=0. An order-(2j+1) tournament with a fixed directed Hamilton spine has T_(2j−1) free chords. In a 2j by 2j board the strictly upper and strictly lower triangles are therefore two copies of the tiling, and the 2j diagonal cells may be reserved for the common spine comparisons. If those are fixed, they are not free choices. Reflect the lower diagram as needed to compare the tilings in the same convention. As slot counts this is exactly
T_(2j−1)+[T_(2j−1)+2j]=T_(2j−1)+T_(2j)=4j².
It is also S_3(2j)−S_3(2j−2)=4j²: adding two Young layers is one square block. At j=3 the dimensions are 15+21=36. This is an indexing of the six-by-six square, not an identification of an arbitrary leftover graph with a Young diagram.

## 2. An actual transfer from the forest to the 3×19 array

Let Q be the square-sum graph on [1,36]. The replay enumerates its 31 Hamilton cycles up to reversal starting at 1. For each cycle C the complement has 21 edges and 15 components, hence is a forest F. The boundary map over F3 of F has image the 21-dimensional space of vertex charges summing to zero on each component, with a unique forest edge flow for each such charge.

Split C into its two alternating perfect matchings. A phase chooses one matching; orient the matched edges along the traversal of the cycle. Use the 18 ordered pairs to fill the free upper-left 2×18 corner of a zero-margin 3×19 array, as 18 columns. The third row and nineteenth column are uniquely determined by the margins. In column j insist the two free entries are (z_j,−z_j). The forest condition on the 36 vertex charges is now exactly a circulation on the directed multigraph obtained by contracting the forest components and retaining the chosen matching (including loops and parallel edges). For c connected components this contracted graph has dimension 18−15+c=3+c. This is neither an arbitrary reshuffling of a 36-dimensional vector space nor a statement equating array counts with Hamilton counts. The Hamilton cycle supplies the coordinate chart.

The third row is now identically zero. The nineteenth-column spill is zero precisely when sum_j z_j=0. This functional vanishes identically on the circulation space iff it is in the row space of the incidence matrix, i.e. iff the contracted components admit a mod-3 potential that rises by one along each oriented matching edge. A loop makes that impossible. Reversing the traversal only changes the potential sign. Exact census (each slash separates dimensions before/after imposing zero spill):

| Pair of phase types of one cycle | Number of cycles |
| --- | ---: |
| 4/3 and 4/3 | 27 |
| 4/3 and 5/4 | 3 |
| 4/3 and 4/4 | 1 |

Thus 59 marked phases have dimension four before requiring a zero spill, three have dimension five; **exactly one of 62 needs no extra condition** to keep the nineteenth column zero. For that witness the directed order starting at 1 is

1,8,17,32,4,5,11,25,24,12,13,36,28,21,15,10,26,23,2,34,30,19,6,3,33,31,18,7,29,20,16,9,27,22,14,35.

Use the matching starting 8→17 and ending 35→1. The potential's three classes hold 3,6,6 forest components (13,13,10 original vertices in one additive normalization). This is a precise ternary cancellation on the physical square-sum chart.

## 3. The unsigned arithmetic and an exact nearby theorem

The question takes one simplex number of each rank 2,3,6,18,36, with zeros allowed. I generated all values up to 250,000,000 (including zeros: 22,361; 1,144; 73; 15; 10). A bitset marks all triangular-plus-tetrahedral sums, then unions its translates by all sixth-rank values. It leaves 5,371,904 holes, the first at 61 and the last at 249,999,993. Testing the holes against the exact higher-rank translates gives zero remaining holes using rank 18 **alone**, and independently zero using rank 36 **alone**. Consequently the five-rank sum covers the entire tested interval, but neither high rank is needed when the other is available on this interval. Run the replay with argument 250000000 for this census.

The existing triangular+tetrahedral congruence result already ensures every local target is soluble; it even holds with the hexagonal lower rail in place of all triangular values. This does not show exact coverage. The number of ordered index tuples with total ≤X is asymptotic to
C X^(13/12),   C=∏_d [(d!)^(1/d) Γ(1+1/d)] / Γ(1+13/12).
Proof: use the mesh sizes X^(−1/d) in each coordinate, S_d(j)=j^d/d!+O(j^(d−1)), and take the volume of the resulting positive superellipsoid, by Dirichlet's integral. In particular the mean representation count grows like X^(1/12); neither this nor local solubility yields a pointwise lower bound. Omitting rank 6 forces the cumulative count to O(X^(11/12)), hence a zero-density represented set; omitting rank 2 or 3 likewise forces zero density. Keeping either one of ranks 18 and 36 is still above the volume threshold. Greedily taking the greatest term not exceeding the remainder at each degree yields an unconditional previous represented point within O(X^(2975/11664)): at degree d the gap to the next value is O(R^(1−1/d)), multiply those five exponents. This is an upper bound on gaps, not their elimination.

A signed alternative *does* cover every N. Write N=4m+r, 0≤r≤3. Among the nonnegative candidates m,m−1,m−2 there is a sum of three squares (zero can be used for small m): the forbidden shapes 4^a(8b+7) occupy only the residues 0,4,7 modulo 8, which have no three consecutive residues. By the three-square theorem (Gauss–Legendre), the chosen m−t equals u²+v²+w². Each 4j² is the difference S_3(2j)−S_3(2j−2), taking the block at j=0 to mean zero. The leftover r+4t lies in [0,11]. Every number in that interval is a sum from {0,1,3,6,10}+{0,1,7}+{0,1}, the small shelves of ranks 2,6,18 (or 36 instead of 18). This proves all-target coverage by at most three paired tetrahedral increments and one small value from each of those shelves. It highlights exactly the missing feature in the original unsigned basis: a tetrahedral **increment** can supply a square at a prescribed scale, while one tetrahedral **value** cannot independently choose and cancel its baseline.
