# From 27 to 125: an exact Pollock-corner fold onto Petersen

This joins the [Paley(27) directed cubical torus](https://github.com/eliottcassidy2000/math/blob/9f3a720df2c3ba117b374ecae3e3f6c551e22b5d/research/hardy-paley27-minority-cubical-torus-and-liftable-symmetries.md), [Pollock's FCC/BCC offset charts](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/research/weil-pollock-fcc-bcc-balanced-cubic-seams.md), and the [conditional Moore-57 global order-125 checksum](https://github.com/eliottcassidy2000/math/blob/79386957ef5601f30ff9fbcfce952df671b67837/research/cauchy-moore-five-adic-global-sum-and-port-checksum.md). The new bridge is an exact face/interior graph on a cut-off tetrahedral corner. It distinguishes the geometric 5³ addresses from the cyclic checksum.

## Keep one cube and its three named pieces

Use x,y,z∈{0,…,n−1} and a=n−1. Cut off x+y+z<a and x+y+z>2a. Each cut corner has binom(n+1,3) sites by stars and bars; their complement has O(n)=(2n³+n)/3. In particular
    27  = 4 + 19 + 4,
    125 = 20 + 85 + 20.
The marked affine coordinates u=x+y−a, v=y+z−a, w=z+x−a have linear determinant 2. The middle piece is exactly the parity lattice u+v+w≡a mod 2 inside |u|+|v|+|w|≤a: the four independent pairs of sign inequalities are the three cube bounds and a≤x+y+z≤2a. At odd n this is the FCC parity sheet inside an octahedron, not its rhombic-dodecahedral Voronoi cell. Over residues mod odd n, determinant 2 is a unit, so the coordinate change still retains all cube addresses. At n=3 the original coordinate lines carry the old planar degree-two C₃ cycles of the Paley minority torus. The following incidence graph is a *different* graph on the corner, not its induced Paley graph.

## Put back the marked corner, now with incidence edges

On the lower corner send (x,y,z) to the three-subset {x+1,x+y+2,x+y+z+3} of [n+1]. This is a bijection. Mark the symbol n+1: the outer triangular face x+y+z=n−2 consists precisely of subsets containing that symbol. Erase it on the face, so the face labels are the two-subsets of [n], and the strict interior labels are the three-subsets of [n]. Join a two-subset to a three-subset when it is contained in the latter. The degrees are (n−2,3).

* At n=3 the four corner sites give one parent (the full triple) and three children (its pairs), an ordinary planar three-arm star. This is a literal four-site incidence analogue of the archived Berggren parent/children motif; it does not identify their arithmetic.
* At n=5 the twenty corner sites give two shores of ten and become cubic. Complement in [5] swaps the two shores and preserves incidence. The quotient vertices are the ten unordered complementary pairs, represented by their two-subsets. There is an edge exactly when the two representing pairs are disjoint. This is the Petersen graph KG(5,2), and the original incidence graph is its bipartite double cover (Desargues graph). For example the pentagon 12→34→15→23→45→12 lifts to a ten-cycle, changing sheets after its first tour. The Petersen radius-two count is 1+3+6: for a given pair there are three disjoint pairs, and every overlapping pair has exactly one common disjoint pair. This is the actual cubic diameter-two Moore structure, not just a count matching 125.
* The fixed face/interior construction is cubic, and complement can exchange the two ranks, **only at n=5**. The first two Fermat primes give the 3→5 comparison, but the mechanism is n−2=3, not primality or a criterion on later Fermat primes.

Direct enumeration at n=3,5,7 gives middle-piece sizes 19,85,231 and incidence edge counts 3,30,105, agreeing with the formulas.

## Where the other 125 lives

The geometric 125 addresses are (Z/5)³; the conditional Moore-57 deep read is the **sum** modulo 125, a cyclic group with an element of order 125. These are not isomorphic additive registers: every geometric direction has order dividing five. Writing a cyclic sum with three base-five digits gives an address bijection only after carrying. Thus the same cube size supports both the explicit Petersen corner fold and a genuinely deeper arithmetic channel, but neither produces the other. This does not prove Pollock for general targets or imply existence of Moore-57.
