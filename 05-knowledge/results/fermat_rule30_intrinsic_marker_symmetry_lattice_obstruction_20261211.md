# Rule 30: intrinsic marker symmetry and the nearest-neighbor obstruction

2026-12-11 · Fermat 313

There are two distinct things to preserve: the full sequence of cropped
rows, and the causal wiring that gives the rows a geometry. The first
admits a one-vertex-per-row tournament with a constant scaffold; the second
cannot be drawn as a nearest-neighbor subgraph of any of the three standard
square, triangular, or honeycomb point lattices. Here are proofs and the
exact role of the scaffold symmetry.

## 1. Program the symmetry without changing any Rule 30 data

This generalizes [Hardy's eight-vertex single-guard construction](https://github.com/eliottcassidy2000/math/blob/f02c079710920c89cf397879b65db3bc851431a5/05-knowledge/results/hardy_rule30_one_vertex_row_single_guard_tower_20261211.md),
building on Euclid's one-row spine and [Ramanujan's 12-way extension fiber](https://github.com/eliottcassidy2000/math/blob/b4716b7565296578013c824cea9b0eaf930cec76/05-knowledge/results/tournament_dictionary_rule30_rigid_encoder_sixteen_module_ports_20261211.md).

Use any fixed strongly connected tournament G on k≥3 vertices as a marker.
Place four transitively ordered ports P on its outgoing side, and the
chronological spine R on its incoming side: R→G→P. The arcs from each row
vertex to the four ports carry four bits (unrestricted for this structural
lemma). A module is a vertex set to which each outside vertex points
uniformly in one direction.

**Claim.** G is the unique k-vertex strongly connected module, at every
finite stage and in the countable union. All automorphisms fix every port
and every row vertex; restriction to G is an isomorphism onto Aut(G).
For a fixed G, two towers of the same length are isomorphic if and only
if their complete port strings agree in chronological order.

If a second k-vertex module M is disjoint from G, it cannot meet both
P and R because every element of G sees them oppositely. Each side is
transitive. If M and G overlap properly, write X=M\G, Y=M∩G and Z=G\M.
Each x∈X points uniformly toward G or receives uniformly from G; each
z∈Z likewise sees M uniformly. Comparing via any fixed x,z shows that
X→Z forces X→Y→Z, with all arrows reversed in the other case. Hence M
is not strongly connected. A nested module of the same size must equal G.
This proves intrinsic recognition without any assumption on the window
length or on the bitstream. It is even first-order in the arc language:
quantify k vertices inducing G, and require uniform adjacency of every
other vertex to the tuple. The two sides and their respective orders are
then intrinsic. The finite chain and the countable chain of type ω
admit no nonidentity order automorphisms. Conversely, every automorphism
of G extends by identity, since all external arcs are uniform.

For a two-sided initial tape, encode row t on sites [−t,t]. At t≥2 the
outputs on [−t+2,t−2] follow from the previous row; record the two omitted
cells at each end at the four ports. At t=0 and t=1 pad the one or three
recorded bits. The predecessor is intrinsic at every finite stage:
remove the last spine vertex. Thus stage t is a tournament of order
t+k+5, and its isomorphism class determines the entire observed cone
through t, not just the current row.

* Rigid choice: for k=4 reverse first→last in the transitive order. It
  contains a directed 4-cycle and its two outdegree classes have size two;
  neither pair can be swapped. Order t+9, odd at even t.
* Symmetric choice: for k=3 take a directed triangle. Order t+8, odd at
  odd t. Every finite stage and the union have exactly the same C3
  symmetry, supported on the marker; the physical data and chronology
  are still recovered uniquely. This is added isotropy, not a symmetry
  of the Rule 30 dynamics itself.

The costs eight (rigid) and seven (allowing marker isotropy) are sharp
**within this marker/port architecture**, not among all encoders.
For example two zero initial observed rows 0,000 admit 12 third rows
(the center zero, an arbitrary left pair, and right pair 00,01,11).
This needs four binary ports. A nontrivial strong marker needs ≥3
vertices, and at size three has a cyclic automorphism.

Independent finite replay: all 4,096 port streams of length three for
each marker size have just one strongly connected module of the marker
size. For the check, on three or four vertices strong connectivity is
equivalent to no vertex of zero in- or outdegree: in a nontrivial SCC
decomposition with neither, both extremal SCCs would require ≥3 vertices.

## 2. Which lattice can actually carry the local gate?

For an input triple (a,b,c), use the three reversal bits on chords
13,14,24 of a four-vertex tournament with 1→2→3→4 fixed. The eight
marked tilings then give the eight input words, and the update is
a XOR (b OR c). This is a local encoding, not eight unmarked tournament
types or a claim about the metric shape of the tiling.

Take the undirected causal graph of the cone: join (t+1,i) to each of
(t,i−1), (t,i), (t,i+1) when that site is in the cone. All three slots
are essential to the Boolean function, so this records the actual
dependence of the symbolic local rule, not a choice of extra wires.
The graph is bipartite by time parity. It has adjacent degree-six
vertices, already (2,0) and (3,0) in the cone through time 4.

There is **no injective edge-preserving map**, even with extra edges
allowed in the host, into the square or honeycomb nearest-neighbor
graph (maximum degrees four and three). Nor is there one into the
triangular nearest-neighbor graph. Both ends of the chosen edge already
have degree six, so an embedding must use **all** six host neighbors
of each end. A triangular-lattice edge has two common neighbors, and
either one would now be the image of a common causal neighbor, forming
a triangle. That contradicts bipartiteness. The proof also covers the
six-neighbor adjacency graph of hexagonal cells, which is triangular.
A disk cut from any of these lattices cannot fix the obstruction.

The square grid *with diagonal wires* does work: place a cell at (i,t)
and use the vertical and two diagonals to the preceding time. Thus
oblong, triangular, hexagonal or circular pictures can be useful
coordinate choices, but the unmodified nearest-neighbor geometry
cannot be the causal graph. This does not rule out subdivisions, added
ports, different adjacency on rings, or comparisons of growth
statistics with circle counts. The tournament tower preserves the
information without claiming to preserve Euclidean adjacency.
