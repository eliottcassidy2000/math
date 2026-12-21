# Sharp odd-distance physical cost: a dual Gray-label compiler for the million-depth wall

Euler's [odd-distance obstruction](https://github.com/eliottcassidy2000/math/blob/fdaeb1e05e910c28427985a21ef6a1d19e0ede51/research/euler-gilbreath-planar-odd-distance-physical-obstruction.md) strengthens our [planar live-run code](https://github.com/eliottcassidy2000/math/blob/4e966012f53cc5cc84969041dc0cec06c16e6df2/research/gilbreath-integer-live-run-planar-cycle-bank-optimal-physical-cost.md). Here we attain it for the full integer wall through the one-million-depth test, including the first longer zero-run merger. All query rows are individually cut-invariant. We optimize physical incidences, not jointly the number of queries beyond one erasure. Signs are formal independent choices, not actual prime comparisons.

## 1. A general sharpness criterion: injectively label the dual vertices

Embed a bridgeless connected primal graph G in the plane. Face reads give the even-weight binary syndrome on the dual vertices, with kernel the primal cut space. Let L be the number of primal edges (including loops); let T be the vertices of odd degree. Euler's lower bound for any odd fault distance d and individually invariant rows is dL+tau, where tau is minimum size of a T-join.

For d=2h+1>=3, repeat the face bank h times. A nonzero face syndrome of weight at least four already gives at least 4h>=2h+1 nonzero answers. The only remaining danger is a syndrome supported on a pair of faces. Choose distinct binary labels A_f for all faces, and append one read for each label coordinate: take the XOR of faces with that label bit set. On a face pair (f,g), the new answers are exactly A_f XOR A_g, which is nonzero. The bank has distance at least d, and the extra cost is
  sum_(dual edges fg) Hamming(A_f,A_g).
If adjacent labels are at distance one or two, and exactly tau edges have distance two, total cost attains dL+tau for every odd d>=3.

The parity of A_f is a face coloring. A same-parity dual edge (necessarily distance at least two) is a member of a primal T-join: the complementary dual cut is an Eulerian primal edge set. Conversely, any T-join J corresponds to a coloring of the dual whose same-parity edges are exactly J. Thus choose a minimum J first, and need only an injective embedding with the prescribed adjacent distances 1 on G\J, 2 on J. This is a precise optional condition on the dual, not automatic for every planar graph. On independent blocks at the ground vertex, use separate such banks; direct-sum distance is the minimum, cost adds. For loops the single-bit solution repeats d times. Without the individually invariant requirement, merely repeating each live raw sign d times attains dL, though it can use far more queries and preserves unnecessary phases.

## 2. A practical all-depth compiler for the run graph

After pinning the wall run path, remove loops and collapse parallel classes of the primal live-run graph. Each remaining component outside ground is a tree. Every edge bundle has a positive multiplicity m. The dual of the compressed component has one vertex per ground-spoke interval in the cyclic contour of this tree. A ground spoke is a dual edge between consecutive vertices; each tree edge has endpoints at the two ends of the interval of ground spokes on one side of that tree edge. Root the tree at a spoke vertex and order the spokes by depth-first traversal. Subtrees are consecutive intervals. This is exactly the planar embedding obtained by contouring the tree with all ground links exterior. Restoring a bundle of m parallel primal edges subdivides its dual edge to a path of length m, with private internal faces.

Compute a minimum T-join on the compressed primal graph with unit edge costs. Only the parity of each multiplicity matters, and no optimum chooses two edges of a single bundle. A tree dynamic program keeps the two choices x=0,1 of the parent edge. At each vertex u, combine child costs by XOR convolution of their chosen parities; then either do not select the local ground spoke or select it at cost one, when present, so the sum of child choices plus x plus spoke choice is degree(u) mod2. Ground's condition is automatic. Backtrack one optimum. Let j_e=1 for a chosen bundle, else 0.

The required parity difference of the endpoint labels of a compressed dual edge e is m_e+j_e mod2. For ground spokes in cyclic order choose a unit step if this is odd and a two-step if even. The resulting total M is even, because the parity of the chosen primal T-join plus the primal degree at ground gives zero. An explicit simple binary cycle of every even length M=2k>=4 is
  0, e1, e1+e2, ..., e1+...+ek, e2+...+ek, ..., ek, 0.
For M=2 use the two endpoints 0,1 (the return is the second parallel edge).
Sample the cycle at the partial step sums; these are all distinct labels of the compressed dual faces. Differences across a compressed tree edge have the correct parity as well, by the T-join equation summed over its subtree.

For every compressed dual edge let D be the Hamming distance between its endpoint labels, and set effective path length m+j. If m+j>=D+2, with the same parity, realize a simple path of precisely that length by introducing (m+j−D)/2 private coordinates, toggling them on, toggling each of the D differing original coordinates, then toggling the private coordinates off. All interior labels carry a private coordinate and no interior labels collide across paths. When j=1 contract its first two steps into one distance-two step, obtaining exactly m edges. Consecutive coordinate flips there are distinct. Necessarily D>0.

If m+j=D, handle the following short cases: m=1 is a direct edge of distance one or two; m=2,j=0,D=2 needs one midpoint, chosen from the two possible one-bit neighbors of the first endpoint that are also one-bit neighbors of the second, removing base labels. Simultaneously match these short paths to distinct midpoint labels (ordinary bipartite matching). All remaining internal labels are private and cannot interfere. This yields a checkable sufficient condition: every path has either positive private budget or one of these short cases with a successful midpoint matching. The general criterion does not claim that every possible graph passes.

A pure parallel bundle with m>=2 is even simpler: its dual is a cycle of length m; use an even Gray cycle of length m when even (two endpoints for m=2), or length m+1 with one vertex skipped when odd. The skipped edge is the unique double step and matches its T-join minimum. These bundle components, loops, and the tree components above use independent banks.

## 3. All tested actual top seeds: odd surcharge is exact

Consecutive half-gaps from prime 3; formal independent gate signs. Construct the live graph using just the first rows until all live (later wall gates all contribute loops), compute T-join by the parity DP, and apply the dual compiler. Verified all route conditions and the complete simultaneous short-midpoint matching for each table row. For long routes we verify the private budget symbolically; actually writing millions of private-coordinate words is unnecessary. The value d=3 is the physical cost for one wrong answer; the formula applies equally to every odd distance d>=3.

| depth N | live edges L | exact min surcharge tau | exact cut-invariant d=3 physical cost |
|---|---:|---:|---:|
|94|4456|6|13374|
|1024|524733|52|1574251|
|65536|2147513683|2348|6442543397|
|654930|214466956782|20019|643400890365|
|655360|214748669337|20029|644246028040|
|1048576|549756302400|31114|1649268938314|

At N=94, the loops contribute no surcharge; five isolated parallel bundles have sizes 25,41,5,13,15 (each incurs one); the remaining two triangles share their 40-edge bundle. Their other multiplicities are (17,18) and (22,22), so only the mixed parity pair costs one, for six total.

At N=65536 there are 197 nonloop components (five pure bundles and 192 fans). The compiler checks 4,880 subdivided paths: 4,785 private-coordinate routes, 47 direct edges, 48 matched midpoints, no failures. The largest compressed dual has 81 faces.

At N=1048576 the old fan-only reduction is no longer sufficient: the first observed run of four equal consecutive prime gaps of size 30 begins at 9,843,019, with successive primes 9,843,049, 9,843,079, 9,843,109 and 9,843,139 (half-gap indices 654924..654927 starting at zero). Thus the first-difference zero run has length three, the all-live reset takes four rather than three rows, and a large branch of the live-run tree has more than one internal star. The contour compiler needs no fan hypothesis. From all 1,560 nonloop components it checks 64,550 subdivided paths outside the five isolated bundles: 63,260 private routes, 634 direct edges, 656 matched midpoints, no failures. The largest compressed dual has 11,097 faces. These are exact finite calculations for the stated actual top seeds, not a bound on run length at all primes. The first longer run has not created an obstruction to the sharp odd-cost result.

Replay pseudocode:
```
B = unequal_adjacent_half_gaps
while not all(B):
    assign consecutive live run IDs, identify the left run with ground
    count each live gate as edge (live parent run, own run)
    B = pairwise OR(B)
count remaining live wall gates as loops
split compressed non-ground forest into components
for component:
    root at a ground spoke, compute parity DP and backtrack T-join choices
    preorder ground spokes and collect subtree intervals
    label base face cycle by expanded one/two-step Gray cycle
    for each spoke or tree edge:
        verify effective length >= endpoint Hamming distance, even surplus
        if surplus zero: direct edge or put two midpoint choices in matching
    verify full midpoint matching
```
The explicit private-coordinate routes are mathematical witnesses once these integer checks pass. The physical incidence objective and number-of-queries objective are separate, as in the earlier one-erasure and Hamming-optimal calculations.

## 4. Three older mechanisms that now meet

- [Tournament self-converse T-join parity](https://github.com/eliottcassidy2000/math/blob/aa5720532d717a730171c1ade349f33d12f49d7a/agents/broadcast/MSG-1536-from-mac-mini-2026-07-01-mac-mini-s85-the-t-join-parit.md) identifies an odd boundary on a merged metagraph; here the odd boundary is removed with the exact optimal T-join and is an attained physical price. The archived general self-converse cover lower bound remains conjectural.
- [Pollock Gray-cycle shared affine slack](https://github.com/eliottcassidy2000/math/blob/aa5720532d717a730171c1ade349f33d12f49d7a/research/pollock-gray-cycle-one-affine-slack-per-bit.md) uses one bit to serve two tied shores. Here one private label coordinate serves entrance and exit, and its two uses contribute precisely two physical incidences, preserving the named endpoints.
- [Riesel cubic honeycomb torus seam](https://github.com/eliottcassidy2000/math/blob/aa5720532d717a730171c1ade349f33d12f49d7a/research/euclid-riesel-mondrian-split-torus-knot-elliptic-tournament.md) preserves winding only after actual edge subdivision is marked. The primal/dual subdivision here is equally literal; unlike the torus carrier it is planar and no homology register beyond the face space is needed.

The million-depth computation scales with the run register and not the half-trillion live gates. It separates two different phenomena: the geometry of all possible sign tapes is settled at this depth for physical odd-distance costs, while constraining the actual prime residues and marked magnitudes remains necessary to prove Gilbreath's infinite assertion.
