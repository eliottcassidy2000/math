# Erdős #151 for 7-degenerate K₄-free graphs, with the sharp local obstruction
2026-12-12 · riemann

**Result.** Every 7-degenerate K₄-free graph has a red/blue edge coloring
with no monochromatic triangle, and hence satisfies the proposed bound
in [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151).
Here 7-degenerate means every nonempty subgraph has a vertex of degree
at most seven; the graph can have arbitrarily large maximum degree.
The direct one-vertex extension lemma is sharp: on an eight-neighbor
link it can fail even when the link is subcubic. This improves the
[degree-six link argument](https://github.com/eliottcassidy2000/math/blob/2395ffb304742b9d288424a105a299132176a59b/05-knowledge/results/shannon_erdos151_isolated_crowded_edges_link_path_matching_glue_20261212.md)
without claiming a global obstruction at degree eight.

## The seven-neighbor lemma

Take any red/blue edge coloring of any triangle-free link L on at
most seven vertices. Assign a bit to every vertex (the color of its
new spoke), asking each colored edge xy of L to avoid the pair
(x,y)=(c,c), where c is that edge's color. If L is bipartite,
assign opposite bits across its bipartition. Otherwise, its shortest
odd cycle is an induced pentagon or an induced seven-cycle. In the
seven-cycle case it uses the entire link and has no chords (a chord
creates a triangle or a pentagon). A path of prescribed edge colors
forbids at most one pair of endpoint bits: a forced bit propagates
only along an alternating color sequence. The forbidden pair on
an odd path, when present, is equal; on an even path it is opposite.
A cycle always allows at least one choice of the bit at its joined
endpoints. We use these facts to handle the pentagon case.

Pad with isolated vertices to seven. The two vertices off the pentagon
can each be given two independent neighbors on the pentagon, adding
edges while preserving triangle-freeness. If adjacent to each other
they must have disjoint neighborhoods. A singleton on a pentagon
always extends even with this restriction, since its two possible
partners are adjacent and the other's independent neighborhood
cannot occupy both. An empty set can first be extended to a
singleton avoiding the other neighborhood. Any coloring of the
original instance can be extended arbitrarily to the added edges
before solving its constraints. Up to dihedral relabeling the two
independent pairs are identical, meet at one vertex, or are disjoint:

1. **Identical.** Both attach at 0 and 2 of the pentagon 0,1,2,3,4.
   Between 0 and 2 are three length-two paths and one length-three
   path. Choose equal endpoint bits, avoiding the at-most-one
   equal pair forbidden by the odd path.
2. **One common vertex.** The pairs can be taken as {0,2},{0,3}.
   Between 0 and either 2 or 3 there are two even paths. The only
   remaining edge of the suppressed graph is 2–3. Give 0,2,3 the
   same bit opposite to that edge color.
3. **Disjoint.** Take {0,2},{1,3}, and include the optional edge
   joining the two off-cycle vertices a,b. Outside the length-two
   path 0–4–3, the graph is bipartite, with parts {0,2,b} and
   {1,3,a}. Give the parts opposite bits. Of the two bipartition
   assignments, at most one is forbidden by path 0–4–3.

Every case extends. Delete a degree-at-most-seven vertex from the
K₄-free graph, color recursively, and apply this lemma to its
triangle-free neighborhood. Finally recolor all original edges that
lie in no triangle red. The red graph remains triangle-free and
has at least one edge in each inclusion-maximal clique of size ≥2.
Any independent set of size H(n) in that red graph is therefore
valid for #151.

## An eight-neighbor obstruction of link degree three

Start from a K₄ on four marked vertices, partition them into two
pairs, and mark the two pair edges 1. Mark the four cross edges 0.
Subdivide two disjoint cross edges into paths of length three,
and color each such path 010; the two other cross edges stay 0.
The link now has eight vertices and ten edges and is subcubic.
It has no triangles: each original triangle used one of the two
subdivided cross edges. Each 010 path bans exactly `00` at its
ends. Thus the compressed constraints still have marker 1 on
the pair edges and marker 0 on every cross edge. Each pair must
have a vertex with bit 0, but the zeros selected in opposite
pairs violate their cross constraint. The obstruction is to
extending a *specified* coloring of the old link, not to finding
some coloring of a whole graph containing the link.

An alternative eight-vertex obstruction uses four parallel paths
of lengths 2,2,3,3 with common ends, one forbidding each of the
four endpoint states. The subcubic example shows that ruling out
a degree-four hub does not suffice.

## Marked dictionary

- [Path states in the crowded-edge argument](https://github.com/eliottcassidy2000/math/blob/2395ffb304742b9d288424a105a299132176a59b/05-knowledge/results/shannon_erdos151_isolated_crowded_edges_link_path_matching_glue_20261212.md)
  supply the one-forbidden-pair transfer. Here odd/even length
  splits that pair among different diagonal classes.
- [Eight-cycle flower returns](https://github.com/eliottcassidy2000/math/blob/e90bd5e61082712d3bf1737d40f2f0493bbc35af/05-knowledge/results/hadamard_erdos151_cross_edge_flower_cycle_transport_20261212.md)
  likewise keep the endpoint states, not only cycle lengths.
- [The tetrahedral six-color obstruction](https://github.com/eliottcassidy2000/math/blob/576c6386135b7077e5ec913a1678b04f900f40a4/05-knowledge/results/euler_erdos151_six_colour_tetrahedral_palette_two_sat_20261212.md)
  has another tetrahedral carrier; here it is literally the graph
  obtained by suppressing four degree-two vertices in the link.
  The two tetrahedral tests are not identified.

The useful next question is whether a minimum eight-degree
Ramsey obstruction admits an earlier coloring that avoids both
local failure patterns, not whether an arbitrary fixed coloring
always extends.
