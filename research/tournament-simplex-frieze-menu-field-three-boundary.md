# Two legal frieze fillers per edge already make simplex gluing NP-complete

The [fixed frieze–MC3 simplex model](https://github.com/eliottcassidy2000/math/blob/0f70a2da97750fc44e8c0e2530f2b1d3c6837b90/research/tournament-simplex-frieze-mc3-synchronized-fibers.md) integrates one congruence class per edge in polynomial bit time. Let an edge now offer a menu of diamonds, any one of which may be chosen. A legal joint filling must still assign one coordinate per vertex, with every chosen filler equal to the difference of the endpoint coordinates.

**Exact boundary at the first two fields.** Over F₂ and for arbitrary menus, the problem is linear: union all permitted fillers into a subset of F₂. An empty subset rejects, a singleton gives an affine equation, and the full field supplies no condition. Gaussian elimination tests feasibility, counts all height assignments ignoring duplicate menu realizations, and recovers an assignment. The same algorithm also counts marked settings if each diamond with identical legal filler is identified; the claim here is about distinct height tuples, not arbitrary duplicated alternative counts.

Over F₃, existence is NP-complete even when the tournament is transitive, every arc has just one or two menu entries, and there are only three diamond types in the entire input. To encode [graph 3-colorability](https://doi.org/10.1016/0304-3975(76)90059-1), take its vertex set in any fixed total order and orient all pairs by that order. On a graph edge offer the determinant-one matrices
```
[1 1]     [1 1]
[1 z] or  [0 z]
```
which require z=2 and z=1, respectively, modulo 3. On a nonedge offer just [0 1; −1 z], which accepts any z. Hence x_v−x_u is nonzero exactly where a proper coloring demands different colors. Each color assignment has exactly one legal menu selection and conversely every accepted setting/equilibrium pair gives one color assignment. Over each fixed setting even local triangle/cycle repairs and the polynomial CRT verifier are still valid. The complexity enters in choosing which difference to require, not in integrating prescribed differences.

**MC3 readout after pinning.** Add one unconstrained reference vertex and pin its height to zero. The number of pinned fillings becomes exactly the number of proper labeled 3-colorings; one unit step translates all coordinates and gives a free action on the unpinned pair (all differences and selected entries stay unchanged). Thus the number of synchronized 3-cycles before pinning is the same count, without an extra factor of three and without accidentally identifying permutations of the colors on the original graph. With no extra vertex the orbits instead identify global cyclic color shifts.

The obstruction is already present on a simplex whose tournament signs are completely transitive: the hard input sits in the named filler menus. In the original Mondrian problem the missing direction is a faithful geometric implementation of those menus, not another abstract NP-complete marked model. No claim about P versus NP is made.
