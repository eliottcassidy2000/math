# The Fano verifier masks have an exact defect spectrum

The seven Fano lines as sparse verifier masks preserve all covers through defect three, and can fail at four, by the [covering-design criterion](https://github.com/eliottcassidy2000/math/blob/d609d3369159faaacb816f674db47851a7db67dc/research/singleton-sparse-join-covering-design-sharp-preservation.md). The [integer-packing characterization](https://github.com/eliottcassidy2000/abstract-structures/blob/e50e6baa42ab2fe11dd8d201c51b10c030b16cbc/abstract-concepts/singleton-sparse-join-hypergraph-exact-deficit.md) also yields the full sharp shortfall at every defect, not just the first failure.

Write a=floor(d/2)=3b+c, c∈{0,1,2}, where d is the sparse cover defect. Then the sharp maximum shortfall on a full-product support is

    4b                    if c=0 or c=1,
    4b+2                  if c=2.

In particular d=4 and d=5 already allow a shortfall of *two*, although a noncollinear triple only witnesses one. The complementary four-set of a Fano line is the sharper witness. This is a statement about an individual cover, not the difference of optimal costs.

## Integer packing and exact extremizers

Let M(a) be the maximum total of nonnegative integer marks u_v on the seven Fano points with the mark sum on each of the seven lines at most a. Each point is on three lines, so M(a)≤floor(7a/3). The three lines through a point v partition the other six points, and their summed constraints give

    total + 2u_v ≤ 3a.

For c=0 the uniform marks b achieve 7b. For c=1, the floor bound would permit 7b+2; the point inequality would then give u_v≤b at every point, impossible at that total. One isolated increment gives 7b+1. For c=2, add one on the four-point complement of a line. It meets each line in either zero or two points, giving 7b+4 and attaining the floor bound.

For completeness the optimal mark patterns are also explicit:

- At c=0 they are uniformly b, by the point inequality at total 7b.
- At c=2 the point inequality gives u_v≤b+1 everywhere. There cannot be five increments: any line-free set in the Fano plane has at most four points, since, from any of its points, the three lines through that point can contain at most one other member apiece. A deficit below b would require at least five increments to reach total 7b+4. Hence the increments are exactly a four-point cap. Its complement is a line: all six pairs in the cap lie on distinct lines, so the seventh line misses the cap.
- At c=1 the point inequality again permits only increments of +1. In excess over b the total is one. The possibilities are a single +1, two +1 and one −1 on their common line, or +1 on a four-point cap and −1 on its complementary line (the latter two require b≥1). Indeed each pair of increments needs a negative third point on its line and no triple of increments is collinear. Three increments require three distinct negative points, so cannot leave total one; four increments force each point of the complementary line negative, each exactly −1 at the optimal total. These listed marks all satisfy the line inequalities.

## Return to shortfall

At the lighter of the two complementary base unions, the slack is at most a. If its slack is just j, the downward block deviations give an allowable packing of total at most M(j), and the full-product shortfall is at most M(j)−j. The above formulas give M(3b+c)−(3b+c) equal to 4b, 4b, 4b+2 respectively, a nondecreasing sequence. Thus it suffices to take j=a. To attain the bound use one of the maximizing mark vectors as the block deviations in the four-probe construction from the general comparison: take base weights h_i>u_i, two complementary alternatives at h_i±u_i, and set the target k=Σh_i−a. For odd d add one unit to a coordinate outside the base and the local minimum in a single block, as in the radius construction. Every installed line stays within [k,k+d], and the full-product minimum falls short by M(a)−a.

The noncollinear triple and its four-point enlargement are not interchangeable: the latter is the exact defect-four witness. This is a finite Fano-mask invariant for repeatable singleton verification, not a fixed cellular-automaton read bank.
