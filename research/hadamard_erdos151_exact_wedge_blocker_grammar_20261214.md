# Exact wedge-blocker grammar for triangle-free support graphs

This abstracts the [uncapped no-touch obstruction](https://github.com/eliottcassidy2000/math/commit/d2bbd1281966d90aa5500741943bee7bbd6497ce) and tells exactly what those wedge exchanges alone can detect. It is a local result, not a new global threshold for Erdős #151.

Let H be a finite simple triangle-free graph on simple parents. Its forced edges are parent-to-mate, parent-to-incident-representative, and mate-to-mate along H, as in the no-touch proof. For each unordered wedge a-b-c of H, require one of the links D_ab--M_c or D_bc--M_a, but require all edges in the resulting gadget to be free (no triangle). Count minimal choices of those links only, with no prescribed maximum degree and no further exchange tests.

**Theorem.** The gadget is feasible exactly when H contains no K_(2,3). If it is feasible and H has W wedges and s four-cycles, there are exactly 2^(W-3s) minimal choices. These are labeled choices with named parents, representatives, and mates.

## Local incompatibilities are exactly the squares

The edge D_ab--M_c, when available, blocks just one wedge: triangle-freeness of H prevents c from being adjacent to both a and b. The forced graph has no triangles. Adding proposed links cannot make a triangle with a parent and cannot make a triangle of two representatives, since the gadget has no edges between representatives. The only remaining candidate is one representative D_ab and two mates M_c,M_d with cd in H. To be linked to D_ab, each of c,d must be joined by H to one of a,b. They cannot attach on the same end (that would form a triangle in H), so after naming c,d appropriately, the edges ab,bc,cd,da form a square in H. Conversely those opposing payment choices on a square create exactly this forbidden triangle.

For one square, each of its four corners requires a payment by one of its two incident representatives. The conflict just exhibited forbids a representative from paying both corners. Thus the four representatives each pay once. Orient a support edge toward the corner it pays: the only solutions have indegree one at every vertex, hence they are the two directed turns around that square.

## Gluing the square sheets

A wedge lies in two different squares exactly when its two endpoints have at least three common neighbors, which is a K_(2,3). If no such graph occurs, the four wedge variables of every square are disjoint from those of every other square. Even if two squares share a support edge, mixed links from the two squares cannot conflict: any conflict would create a square sharing one of the same wedge variables. All other wedge choices are independent. Therefore there are two choices per square and two per uncovered wedge, giving the stated exponent. Minimality means exactly one link per wedge, since each link pays a unique wedge and deletion cannot produce a triangle.

The other direction is the six-cell contradiction: on a full 2-by-3 chart the three columns each need a rep paying a column wage and the two rows each need at least two reps paying row wages. A rep cannot do both because the two mates would be adjacent across the shores. Seven roles cannot fit in six cells. Thus even nonminimal choices are impossible in this case.

## How to reuse it

A triangle-free chart free of K_(2,3) cannot be knocked out solely by the open-wedge argument, even if it has many overlapping squares at the edge level. It has an explicit blocker realization. To go further, add degree capacities, ordinary outsiders, or a different physical exchange. The right gluing coordinate is the wedge (a choice between two marked links), not the support edge (which can participate in several choices). This complements the atlas's [true-twin spoke states](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-link-extension/true-twin-spoke-states.md): partially overlapping stars can be glued exactly once their actual shared constraints are retained.
