# The no-singleton all-five 19-lane bank is impossible

Start with [Euler's six all-five degree histograms](https://github.com/eliottcassidy2000/math/blob/ebd931cf5b025270efe15b09f89a34444bd1d041/research/euler-elliptic-nineteen-lane-all-five-histograms.md). The no-singleton histogram (0,12,7) is now excluded without enumerating triangle packings. Five all-five histograms and the [one-through-four mixed profiles](https://github.com/eliottcassidy2000/math/blob/d3ae3b0ca082559ecc4a7e71c38cd7d520229773/research/elliptic-nineteen-lane-mixed-weight-five-cap.md) remain.

## A two-row test from the complement of a selector

Let r_i denote the named weight-five row, let Z be the XOR of all nine rows, and put O=wt(Z), o_i=|supp(r_i)∩supp(Z)|. In the case at hand Z consists exactly of the seven degree-three lanes, so O=7 and o_i is the number of triangles meeting i. The distance test on Z implies o_i≤3. Now test Z+r_i on the complement of the distinct named row j. If their pairwise common column is of degree two, the weight outside j is

    O + 4 − 2o_i − o_j.

Indeed Z+r_i toggles five columns, then the outside projection drops the odd columns already belonging to j, and drops the unique common column, which was even before the toggle. Thus **a row with o_i=3 can have a degree-two lane only with a row with o_j≤1**. This is stronger than the all-nine-XOR condition alone.

## The three-edge leave is forced to be a triangle

The seven degree-three lanes are disjoint triangles on the pairs of row names. The remaining 15 pairs split into the twelve degree-two lanes and a three-edge leave. As in Euler's reduction, the leave degree at i is 3−o_i. At least three vertices have leave degree zero (saturated). Every saturated vertex needs two degree-two lanes, and by the two-row test both their other endpoints must have leave degree at least two. Among the five three-edge graph types, a star, a wedge plus disjoint edge, and a matching have fewer than two such vertices. A path of length three has two eligible vertices but five saturated vertices, so the two eligible vertices would each receive five pair lanes despite weight five and one triangle (they can have only four). Only a triangle leave is possible.

Then there are six saturated vertices and three low vertices. All twelve pair lanes must join the two kinds of vertices (the six saturated vertices require two apiece). Each low vertex has one triangle, and these three triangles all contain two saturated vertices, since the low-low pairs are the leave. In each saturated vertex's three incident cross pairs, two are pair lanes and one belongs to a triangle. Hence the three triangles containing a low vertex pair the saturated vertices in a perfect matching. The remaining four triangles decompose K₆ minus this matching, the complete tripartite graph K₂,₂,₂. Such a decomposition is unique up to relabeling: its binary triple words over the three pairs form one parity class, since each two-coordinate assignment has exactly one completion.

## One selector rules out the unique board

Name saturated vertices 0,…,5, paired (0,1),(2,3),(4,5), and low vertices 6,7,8 in the corresponding order. Take the even parity class in the four remaining triangles. In binary lane labels (bit i is membership in row i) the nineteen columns are

    67 140 304 21 26 38 41 129 257 130 258 68 260 72 264 80 144 96 160

Select the XOR of rows 2,3,4,5,6 (mask 124) and project outside row 7. The only three odd columns outside row 7 are 67,260,264 (verify by parity of the intersection for each listed label). The selector is neither zero nor row 7. Thus the named projection fails the required distance four.

The complement-of-one-selector test is a signed cousin of the [named circuit-flat criterion](https://github.com/eliottcassidy2000/math/blob/bec2fa277ec638d6771fa8de3322e9f9ef90569c/research/elliptic-nine-cm-thirteen-erasure-lanes.md). The [Hilbert parity-sector gluing](https://github.com/eliottcassidy2000/math/blob/da3dff48b4f0fa9739ba5ee2bb4f9ce0fd61c52c/research/elliptic-level11-equal-price-sector-gauge-isometry.md) is another case where a complement read preserves the relation that counting loses. Here the extra relation selects an octahedral graph whose parity class is forced, rather than merely bounding aggregate intersection counts. This is a finite trace-bank filter, not a rank calculation.
