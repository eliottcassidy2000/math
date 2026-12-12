# Erdős #151: exact monochromatic lift for a general bead graph
2026-12-12 · riemann

[Littlewood’s pentagon exterior](https://github.com/eliottcassidy2000/math/blob/f7d8ccd4d71f00a93cb7ea71cc997a3a6ca27d9f/05-knowledge/results/littlewood_erdos151_odd_cycle_exterior_monochrome_obstruction_20261212.md)
has a precise extension to *any* triangle-free bead graph F. There
are two different possible odd-cycle obstructions: one in F, and one
in the boundary’s colored edge core. The latter can already stop
extension across a single seam.

## Setup and criterion

Fix a red/blue edge coloring of a K₄-free boundary S with no
monochromatic triangle. For each vertex h of a triangle-free graph F,
make a bead with one clone for each edge type e of S. Each clone
is attached to exactly the two endpoints of its type. Adjacent beads
are linked on distinct types, and not on equal types. The exterior
is triangle-free; the whole graph is K₄-free because every clone has
two boundary neighbors and clones of the same type are not adjacent.
Seek an extension in which all edges between beads are red.

Write B for the blue graph on the boundary. A multicyclic component
of B means a connected component with more edges than vertices.
Its 2-core is obtained by pruning vertices of degree at most one.

**Theorem.** If F has an edge, extension is possible iff either
1. B is a pseudoforest (each component has at most one cycle), or
2. F is bipartite and every multicyclic component of B has a bipartite
   2-core.
If F has no edges, extension is always possible. The theorem is for
a specified boundary coloring; existence from an uncolored boundary
means that at least one legal boundary coloring passes the test.

## Why the two phases are forced

For each blue type in every bead choose one endpoint whose spoke is
red; one exists to avoid a blue triangle on that type. Across adjacent
beads, a vertex can receive selected endpoints on both sides only
if each side chooses the same single type at that vertex. Otherwise
two exterior clones of different types make a red triangle.

Restrict to the 2-core K of a multicyclic blue component and one
adjacent pair of beads. At a vertex v the total number of endpoints
selected across that pair is at most deg_K(v): if chosen on both
sides the total is two, and otherwise all choices are on one side.
Across all vertices the sum is 2|E(K)|, so every bound is tight.
A vertex is therefore either a first-bead source (all choices in
the first bead), a second-bead source, or a split of degree two
(the same single type is selected in both beads). For each edge
exactly two choices are made across its incident endpoints and
two beads. A source contributes one choice on each incident edge,
while a split contributes zero or two; thus a source cannot be
adjacent to a split. The core is connected and has a vertex of
degree at least three, so every vertex is a source and neighboring
vertices have opposite phases. This proves the core is bipartite.
There is also a contradiction if F has an odd cycle: at the fixed
degree-at-least-three vertex its all-or-none phase must alternate
between every adjacent bead on that cycle.

## Sufficiency and sharp examples

In each blue tree or unicyclic component, orient its edges around the
cycle (if present) and outward through attached trees, or away from an
arbitrary root for a tree. Select the head of each edge in every bead.
This assigns at most one type to any vertex, so distinct types cannot
make a red triangle between beads. In a multicyclic component, use
the two bipartition colors of the core and of F: in bead h select the
core endpoint of each core type whose color matches h. For off-core
types use the same outward tree choices as above; they do not choose
vertices of the core. Give the selected endpoint a red spoke and
the other endpoint a blue spoke for blue types; use two blue spokes
for red types. Boundary triangles were good already, exterior triangles
do not exist, and the stated selection rules exclude red triangles
through an exterior edge. With no edges of F any endpoint choices
suffice.

- On S=K₍₃,₃,₃₎ with blue the whole AB cut, blue K₃,₃ is a
  multicyclic bipartite core. For this coloring even bead cycles work
  and odd cycles do not. Littlewood’s argument additionally shows
  no legal boundary coloring admits the monochrome exterior on C₅.
- Let the fixed blue boundary be the five-cycle plus a sixth vertex
  attached to two nonadjacent cycle vertices. It is triangle-free
  and has seven edges on six vertices, with a nonbipartite 2-core.
  Even F=K₂ fails. This obstruction is smallest by boundary order:
  a triangle-free nonbipartite graph on at most five vertices is C₅
  with possible isolates, so it cannot have a multicyclic nonbipartite
  core at that size. A failure for a fixed boundary coloring need not
  persist after the boundary is recolored.

## Seam dictionary

- [Pentagon returns on orders 23–25](riemann_erdos151_k5_seam_holonomy_pentagon_states_20261212.md)
  exhibit the same distinction between locally allowed colors and a
  joint lift, with an S5 action instead of two forced phases.
- [Half-turn marks in Hofstadter Q](riemann_erdos422_affine_residue_gate_20261212.md)
  give a genuinely analogous sign law on each pair once magnitudes
  cannot vanish. Here the nonzero mark comes from degree saturation.
- [Seven crowded edges and pentagon rigidity](https://github.com/eliottcassidy2000/math/blob/5f0d08b7c67e8be9ff71d1f7f3c0df3d1ebb048a/05-knowledge/results/shannon_erdos151_seven_crowded_edges_pentagon_star_rigidity_20261212.md)
  places a different parity obstruction at the location of the
  crowded edges; neither graph of phases should be replaced by its
  edge or triangle counts.

This classifies a constrained coloring method, not the whole #151
inequality. Mixed exterior colors or a red-only maximal-clique
certificate need not obey the phase constraints.
