# Sharp odd-only rank loss among punctured Boolean cubes

[Euler's determinant-three five-point fixture](https://github.com/eliottcassidy2000/math/blob/62777b6b165874977e39f0316e5c71a8a560c9b1/research/euler-punctured-affine-cube-odd-prime-rank-obstruction.md) shows that binary spanning need not survive at odd primes after arbitrary punctures. Here is the sharp number of vertices one can retain while hiding such a rank loss. Let S be a subset of the d-dimensional Boolean cube whose rows (1,x) span modulo two, but not over some field of odd characteristic. Then:

| Cube dimension d | Greatest possible number of retained vertices |
|---:|---:|
| 1,2,3 | No example |
| 4 | 5 |
| d≥5 | **11·2^(d−5)** |

The extremal characteristic is three. In dimension four equality is, up to bit flips and permuting coordinates, the cylinder-free slice of Hamming weight 0 or 3. In dimensions d≥5 equality consists exactly of cylinders from Hamming weights 0 or 3 on five coordinates, or (when available) weights 0, 3 or 6 on six coordinates, up to bit flips and permuting coordinates. This does not conflict with [the universal full- and one-punctured cube erasure guarantees](https://github.com/eliottcassidy2000/math/blob/04acd93a83fb6143f02b95dfc0a0918daea91e20/research/gauss-rank-five-six-erasure-universal-affine-cube.md): the first odd-only failure requires at least 21·2^(d−5) deletions for d≥5.

## A three-bit concentration fact

Three nonzero coefficients in an odd-characteristic field have fibers of size at most three on the Boolean 3-cube. In a fiber, two vertices cannot differ in a single coordinate. If a fiber contains a complementary pair, no third vertex avoids being adjacent to one of them. Otherwise every distinct pair has distance two, so all its vertices have one binary parity and there are at most four. Any three of those vertices force the three coefficients to be equal up to signs: the three pair differences involve the three different coordinate pairs. Flip the necessary bits to make the coefficients equal, which only translates the target. The three-bit distribution then comes from weights 0,1,2,3. In characteristic three its fiber sizes are (2,3,3); otherwise they are (1,3,3,1), so size four never occurs. The two size-three fibers in either case are the weight-one and weight-two fibers.

## Upper bounds by the number of nonzero coefficients

Any odd failure is contained in an affine hyperplane over that field. Let k be its number of nonzero variable coefficients. For k≤3 its slice cannot span in the k support coordinates even over F₂: k=1 or 2 leaves at most k points, and k=3 leaves at most three by the fact above. Adding free coordinates does not repair a failure of the support projection to affinely span.

For k=4, condition on the fourth bit. Each three-bit fiber has size at most three, so at most six vertices lie in the support slice. If six are retained, both conditional fibers have size three, and after the same normalization they have weights one and two. The fourth bit switches those two parities, making the total four-bit parity constant. Thus a binary-spanning subset has at most five. A hyperplane with a slice of exactly five must have conditional sizes 3 and 2, forcing characteristic three and all four coefficients equal up to sign. A size-six slice cannot contain a binary-spanning five-subset either.

For k≥5, fix all variables except five nonzero-coefficient ones. View the five-bit count as four terms from the distribution of the first three variables, shifted by the last two. If all four queried values are distinct their total is at most eight. Otherwise exactly one value repeats, because both shifts are nonzero and the characteristic is odd. There are three distinct values and their total is at most eight, while the repeat has multiplicity at most three. Each five-bit fiber therefore has size at most eleven.

At equality in the last step, the repeated value has multiplicity three and the distribution of the first three variables is entirely on the three queried values. The three-bit analysis forces characteristic three and the first three coefficients to be equal up to sign. Those queried values are then a full affine line of three points; the shifts of the last two variables, being their nonzero differences, lie on its prime-field line. Consequently all five coefficients are equal up to sign. Choosing any five nonzero support positions shows this for every coefficient at equality. With two or more support bits left outside those five, their attainable shifts cover the entire three-point line. Some assignments then hit the weight-one-or-four fiber, of size ten rather than eleven; hence equality requires k=5 or 6. In characteristic at least five the five-bit bound already improves to ten, since multiplicity three on the first three bits then uses four distinct support values, not three.

## Matching slices

In characteristic three, on four or five support coordinates choose the slice of weight 0 or 3. On six choose the slice of weight 0, 3 or 6. These are the zero sets of the sum of support coordinates mod 3. They all span over F₂: the origin is present, differences of weight-three vertices sharing two coordinates produce the even-weight subspace, and one weight-three vertex is odd. In dimension four they contain 5 points, in dimension five 11, and in dimension six 22. Take products with all remaining Boolean coordinates. The other equal-sized slices are bit-flip equivalents, as seen by replacing all support bits by their complements.

All ranks here are for ordinary integer row banks reduced at a field. The question is how many vertices a particular binary-spanning puncture can keep while failing somewhere else, not a new global descent assertion.
