# A physical progression-only Steiner system exists exactly at powers of three

Continue the [odd Mersenne progression clocks](./tournament-mersenne-progression-clock-exact-capacity.md). On the cyclic site set Z/N with N odd and N≥3, require each selected triangle to be an actual arithmetic progression {s−d,s,s+d} with d≠0, without requiring translation invariance of the selected triangles. A Steiner triangle decomposition exists **if and only if N is a power of three**. More generally, if N=3^a M with 3∤M, then all edges between the residue fibers mod 3^a admit a canonical progression decomposition, and the residual search is exactly 3^a independent copies of the progression-packing problem on M sites.

## A single distance count forces divisibility

Fix an odd size M, first with 3∤M. Give each selected progression a midpoint presentation; ambiguity only occurs when 3d=0 and does not arise here. For an undirected nonzero distance d (up to sign), let k_d count selected progressions with that step. Its triangles give two pairs of distance d and one of doubled distance 2d. If every pair is covered once, there are M physical pairs of each distance, so

    2k_d+k_(d/2)=M.

Read these equations around any finite doubling cycle. The constant M/3 solves them over the rationals; subtracting it multiplies consecutive differences by −1/2, so periodicity forces every difference to vanish. That is impossible for integer k_d when 3∤M.

For general N=3^a M, a progression with any one edge inside a fiber of residue mod 3^a has all three vertices in that fiber, because both d and 2d are divisible by 3^a when either is. Therefore a full decomposition must restrict to a full progression decomposition on every M-site fiber. The count above forces M=1. No assumption about the shape of the outer part or invariance is required.

## A ternary construction, with independent residual fibers

Whenever 3 divides N, process all progressions of step d not divisible by 3 by selecting exactly the midpoint class s≡0 mod 3. For a fixed distance d not divisible by 3, the starts of its two short edges are in residues 0 and −d, one from each progression of step d with permitted midpoint. The long edges from permitted progressions of step d/2 have starts in residue −d/2≡d mod 3. Each of the three sets covers its entire residue class of starts bijectively, so every distance-d edge is covered exactly once. The choice of signs of representatives does not change the set of undirected triangles or the sum of the three start classes. This uses only steps connecting the three residue fibers. Now divide the coordinates inside each fiber by 3 and repeat, with any consistent choice of the origin child in that fiber. At a 3-point fiber the selected progression is the three points themselves; choosing one presentation causes no duplicate.

Thus the recursion stops cleanly at a singleton iff the original size is a power of three. At 27 the construction is literally three nested ternary levels, but the underlying group remains cyclic, not a three-dimensional vector space over F_3. The operation chooses actual midpoints and covers exact pairs, rather than replacing the integer board by an abstract affine chart.

There is also a maximality formula for partial packings. The number of selectable outer progressions is bounded by the number of outer pairs divided by three, and the construction attains it. No outer progression shares an edge with an inner progression. Therefore the maximum number of edge-disjoint progressions at N equals
     
    [binom(N,2)−3^a binom(M,2)]/3 + 3^a times the maximum at M.
     
For example when M is an odd Mersenne prime, the previous binary-tree packing solves the inner maximum exactly and describes its pentagon or higher odd-cycle leaves. This theorem is for progressions alone, not legal or mixed triangles in the named 31-site remainder.
