# Hall extension and a preserved odd-return chart

These are extensions of partial girth-five charts, not a full Moore
completion. All original claims about open degree 57 remain open.

## A guaranteed completion of TWO leaf branches

Within the radius-two chart, fix anchor branches A and B with a full
direct matching. The direct matching and every full A-z-B route
already present occupy disjoint cells of a 56-by-56 board: any repeat
would give a triangle or square. The available board is regular
bipartite and decomposes into perfect matchings by successive Hall
matchings. Each fresh branch takes one such matching. Its leaf in
row x is attached to the A-address x and to the offset B-address
specified by that matching. Both head-to-leaf and head-to-root
attachments are part of the radius-two tree.

The construction is valid for genuinely fresh branches (no old leaf
contacts at those branches). A new leaf could cause a short cycle
through both anchors only by duplicating an occupied pair or a
previous direct contact; two leaves in the same fresh branch
cannot repeat an endpoint. A short cycle using two leaves from
different fresh branches would also require a duplicate endpoint
pair. Thus no new triangle or square. With b old branches having
both anchor contacts wherever required, 57-b fresh branches exhaust
the board, saturating both full leaf branches, along with the 58
root/head vertices. This does NOT state that a branch with old
contacts can always be treated as fresh.

Three exact replays:
- The 11-branch translation seed printed in check.js has a return of
  type (21,35). It extends to 3,250 vertices, 11,481 edges, and 170
  saturated vertices, keeping the 63- and 105-cycles.
- Extracting just branches (2,10,14) of the previous 190-strip chart
  keeps its two 21-orbits and likewise saturates two branches (9,465
  edges). The omitted 187 old strips are not claimed to survive this
  particular extension.
- Keeping all 190 old strips, branches 0,28,56 are genuinely fresh.
  Adding their two contacts via Hall gives 14,225 edges and preserves
  all six previous induced 63-cycles.

Additionally a deterministic greedy distance-3 veto search on the
FULL 190-strip chart (seed 117, anchors 2 and 10) adds 97 complete
strips and 31 entries of a last strip, without deleting any contact.
The new graph has 19,352 edges and 145 saturated vertices, so the two
anchor neighborhoods fall short by precisely 25 individual contacts
in strip (10,52). At the frozen 97-strip prefix, 31 is a maximum
matching of the last strip's allowed graph; a bigger improvement
needs different earlier choices. This is a finite certificate,
not a universal obstruction or a claim of optimality over trades.

## The mixing budget is exact as soon as both anchors are saturated

Gauge direct A-B to identity. Let O be an L-address orbit of the
A-C-B return via third branch C, transported back through the direct
matching. The path through C and the direct route consume two
distinct endpoints inside O for each input in O. At a completed
two-anchor board all other 54 routes enumerate the remaining
addresses exactly once, by the absence of triangles and squares:
L-2 routes stay inside O and 56-L exit. Thus a 21-return forces
19 stays and 35 exits at EACH address; a 7-return forces 5 and 49.
This is already true in our two-anchor Hall extensions and does
not require edges between the other branches. At most L-2 outside
branches can preserve O in their entirety. This proves directly
why indefinitely preserving the original two cyclic blocks cannot
saturate two branches.

For the 11-branch translation seed there is even a finite earlier
wall: no twelfth branch can use only translations on the original
21-address block and keep all eleven old strips in that block.
If g_ij is an old gain, a new branch with gains x_i must satisfy
x_i-x_j outside {g_ij} union {g_ik+g_kj : k!=i,j} modulo 21.
These are exactly the triangle and square conditions for its
extension. Gauge x_0=0 and use exact finite constraint search
(check.js). This excludes the specified seed extension only,
not all 12-branch translation charts.

## Where the d+2 simplex rule first fails

Write S_d(i)=binom(i+d-1,d). For d>=6, the first target requiring
more than d+2 terms is exactly 4d+3. Up to this target the only
usable values are 1 and d+1, since the third value is
(d+1)(d+2)/2 > 4d+3. For N=q(d+1)+r and 0<=r<=d, the minimum
is q+r. The first violation is thus q=3,r=d.
For d=4 the first is 29: four ones are required modulo 5, and
25 needs at least three additional pieces among 5 and 15.
For d=5 it is 38: allowing zero or one 21 both give eight terms
using 1,6,21; the next piece exceeds 38. The earlier prefix is
checked by exact dynamic programming.

At 220, which is simultaneously a 20×11 grid, a single tetrahedral
piece, a single dodecahedral piece, and a single 9-simplex piece,
the dimension-five row needs ten terms. The available values are
1,6,21,56,126. Fix the counts of 126 and 56, then minimize over
21 and fill with maximal 6s followed by ones. The six allowed
(126-count,56-count) pairs in order (0,0),(0,1),(0,2),(0,3),
(1,0),(1,1) give minima 15,15,10,10,10,10. One ten-piece sum
is 56+56+4*21+4*6. On the same marks, the Zeckendorf row is
144+55+21, the Goldbach row 107+113.

See ../integer_decomposition_geometry_20261203/README.md for
the universal strip/grid and lattice mesh. Its actual lattice
assignments can also be read in the common binomial basis:
choose j distinct increasing labels on an indexing interval of
length n, then choose their j positive multiplicities totaling d.
This yields exactly binom(d-1,j-1) copies of the binom(n,j)
model for the d-simplex. For fixed N, all polygon side counts
and simplex dimensions whose second allowed part exceeds N
collapse to the identical all-ones row.

Run: node check.js
