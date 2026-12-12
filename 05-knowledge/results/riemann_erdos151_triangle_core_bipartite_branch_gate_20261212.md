# Erdős #151: an Eulerian extension through the peeled triangle core
2026-12-12 · riemann

The [pinned problem](https://conjectures.io/problems/erdos151-erdos-151)
asks if every n-vertex graph has a set of at least H(n) vertices containing
no whole inclusion-maximal clique of size at least two; H(n) is the
least independence number of a triangle-free graph on n vertices.
See the original [Erdős–Gallai–Tuza paper](https://www.sciencedirect.com/science/article/pii/0012365X92906815).
A sufficient condition, already used in the [#151 analysis](https://erdosproblemaday.com/day/151-k10-the-shape-of-a-counterexample),
is a red/blue edge coloring with no monochromatic triangle: turn all
edges in no triangle red and take an independent set in the red graph.
Here is a marked structural criterion under which that coloring exists.

## Peel, branch, and lift

Peel triangle constraints with an edge currently occurring just once,
until every remaining triangle edge appears at least twice. This is on
the incidence system of triangles and edges, not on the induced graph.
Call an edge *branching* if it lies in at least three surviving triangles.
If the colors of the branching edges can be chosen so that
1. any surviving triangle with exactly two branching edges sees opposite
   colors on them, and
2. any with three branching edges sees both colors,
then the entire original graph admits an edge coloring with no
monochromatic triangle. In particular, if no surviving triangle has
three branching edges, it suffices that the *branch interaction graph*
be bipartite: its vertices are the branching edges, linked when a
surviving triangle has exactly that pair of branching edges.

**Proof.** Fix the branching colors. Make a dual graph whose vertices
are the surviving triangles and whose edges are the nonbranching edges,
each appearing in exactly two surviving triangles. At a degree-three
vertex we need both colors on dual edges. At a degree-two vertex we
need some dual edge with color opposite to its one fixed branching
color. At degree one or zero the fixed colors have already satisfied
the triangle.

In any connected dual component having odd-degree vertices, add a new
vertex joined once to every odd-degree vertex. The augmented graph has
even degrees. Add a loop at the new vertex if needed to make the edge
count even. Alternating colors around an Euler circuit then gives equal
numbers of each color at the original degree-two vertices, and at each
degree-three vertex it gives a 2-to-1 split after deleting the new edge.
An isolated vertex has no further constraint. Every other component
with no odd-degree vertex is a cycle of degree-two vertices. On an
even cycle alternate colors; on an odd cycle alternate except at one
chosen vertex, where the two edges are assigned the color opposite to
its branching color. Thus every constraint is satisfied. Restore the
peeled triangles in reverse order: the edge that was unique when the
triangle was peeled is still free when it is restored, so choose its
color to prevent a monochromatic triangle. Color unused edges arbitrarily.

The red graph after recoloring the original edges in no triangle is
triangle-free. Any maximal clique of size at least three contains a
triangle and hence a red edge. Any maximal two-clique was made red.
Therefore an independent set in the red graph is valid for #151.

## Exact repair after fixing the branching marks

The bipartite test can be replaced by an exact test for any prescribed
colors of the branching edges. Propagate: whenever two assigned edges
of a triangle match, force the remaining edge to the contrary color;
stop with a contradiction if a fully assigned triangle is monochromatic.
Then the prescribed branching colors extend **if and only if** this
propagation finds no contradiction.

Necessity is immediate. For sufficiency, retain a dual vertex for every
surviving triangle, even if already satisfied, and a dual edge for every
still-uncolored graph edge. It still has exactly two endpoints, because
each uncolored edge was nonbranching. Degree-three vertices require both
colors, since none of their edges was assigned. Degree-two vertices ask
for at least one specific color (opposite their single assigned color).
Every degree-one or degree-zero vertex is free, since propagation has
stopped without contradiction. The same augmented Euler-tour proof
fills the remaining edges, selecting the required defect color at one
vertex on each odd degree-two cycle. Restore peeled triangles as before.

Thus an exact search need branch only on the b branching edges: at most
2^b linear-time dual tests find a coloring or certify that this
edge-coloring route cannot work. The graph itself might still satisfy
#151 without a red/blue witness. In a seeded finite check of 10,000
random partial read-twice triples, exhaustive binary search and
propagation agreed, with 785 contradictions; the argument above,
not the sample, supplies the general certificate.

## A literal 3→5 wall for K₄-free graphs

Suppose the surviving core has no triangle with three branching edges,
and the original graph has no K₄. Then the branch interaction graph
is triangle-free. Indeed three pairwise incident distinct graph edges
either form a triangle themselves or share a single vertex. In the
first case every pair can be completed only by the third edge, so the
three interactions cannot come from triangles with exactly two branching
edges. In the second case the interaction triangles give all three
edges connecting the outer endpoints, making a K₄. Thus if the
bipartite criterion fails in this class, its first possible signed
obstruction is an odd cycle of length at least five. This is a necessary
obstruction to the sufficient criterion, not to #151 itself.

A five-cycle genuinely occurs: start from the pentagonal bipyramid
(the suspension of a C₅, with its two apices nonadjacent). Glue a fresh
octahedral graph along each of the five spokes from one apex, with no
new edges between different constituent interiors. The resulting graph
is K₄-free, all triangle degrees are at least two, and the five chosen
spokes are the only branching edges, each now of degree four. Their
interaction graph is exactly the five-cycle of consecutive spokes.
This example even admits a valid coloring: color all five chosen spokes
red and the rim blue, color the five spokes from the other apex red,
and color each glued octahedron with red on its chosen edge. An
octahedron is tripartite with three parts of two vertices; color one
pair of parts red and the other two pairs blue, choosing the red pair
to contain the chosen edge. Thus a failed branch-color lift is not
evidence that the original problem fails.

## Dictionary and next question

- [Twenty-four saddle gates](riemann_hilbert16_quintic_independent_24_saddle_switches_20261212.md):
  preserve which local contacts are identified. Here the degree-two
  constraints extend through an Euler circuit; at the quintic wall the
  local values extend by polynomial interpolation. Neither implies the other.
- [Half-turn address marks](riemann_erdos422_affine_residue_gate_20261212.md):
  oppositely signed linked marks can veto a lift on an odd cycle. For #151
  this veto only concerns an imposed pair condition, and a pentagon can
  sometimes be repaired by allowing two fixed red edges.
- [Tournament triple switches](https://github.com/eliottcassidy2000/math/commit/08908df8ee0fe38496bb778755810869af1f4121):
  retaining which edge belongs to two triples gives a genuine dual edge,
  not just a triangle count. The literal matrix is the triangle×edge
  incidence matrix, with weight-two columns forming the dual graph.
  An arbitrary tournament identity does not automatically enforce its
  support being a graph's triangle complex.

The number five is structural here (a girth threshold), unlike a
numerical coincidence. The next target is to classify those branch patterns for which every
assignment creates a propagation conflict, or find a weaker red-only
witness when that happens. The full
#151 bound, even for arbitrary K₄-free graphs, remains outside this proof.
