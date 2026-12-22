# Which tournament-style median fibres are actual K4-free frozen-spoke components?

Status: proved characterization of finite connected binary majority-closed fibres, and hence of finite median graphs via their hyperplane cube. This is a structural complement to [Euler's frozen-shore SCC geodesic criterion](https://github.com/eliottcassidy2000/math/commit/77b4dd36126fb85c54b80e430145167428560028) and the [spoke-product cut theorem](https://github.com/eliottcassidy2000/math/commit/5d49764ef8c1de5ff10e3d58d52126808f3824b8). It does not settle Erdős #151.

## Canonical necessary constraint graph

Let S be a finite family of binary words containing 0, closed under coordinatewise ternary majority, and connected by single-bit flips. Delete constant coordinates. Regard each word as the set of its 1-bits.

Write i ≤ j iff every word containing j contains i. This is a partial order: equality of two distinct active bits throughout S would forbid either changing along a single-bit path. Call i,j conflicting if no word contains both. They are incomparable. Conflict is upward-closed individually in the partial order.

Define the graph K(S) with two sorts of edges:

1. All cover relations of the partial order (forget direction for the graph, retain it for the clause).
2. All minimal conflicting pairs under the product of the partial order, allowing interchange of the two endpoints.

This is a simple graph. All legal words are exactly the order ideals containing no conflicting pair. In fact a majority-closed family is determined by its pair projections: to match k target coordinates, use three matching words on subsets omitting different single coordinates, then take their majority, inducting from pairs. Every active coordinate takes both values, and 0 belongs to S. A pair cannot omit two nonzero words: omitting 10 and 01 would force equality, and omitting 11 with one other word would force one bit zero. Thus the only exclusions are implications or conflict. Cover relations generate all implications by transitivity, and minimal conflicts generate all conflicts by upward closure.

## Theorem

S is realizable, in its existing coordinates, as the entire single-spoke-move component of legal palettes of some K4-free two-shore graph with both shores internally frozen, iff both conditions hold:

- K(S) is triangle-free.
- There is a bit a_i at every vertex i of K(S) such that a_i XOR a_j=1 for each cover edge, and a_i XOR a_j=0 for each minimal conflict edge. Equivalently, every cycle in K(S) has an even number of cover edges.

The realization when these conditions hold is a *single cone*, with h active coordinates, exactly h spokes and h+1 vertices. Its maximum book is at most max(1,Delta(K)), and its maximum degree is h. In particular whenever h≤9 the degree-nine bound is satisfied. Fixed nonmoving coordinates are unnecessary. The characterization is about a legal frozen component, not arbitrary projections or embeddings into a larger space with auxiliary moves.

## Necessity: the canonical graph cannot be bypassed with extra frozen variables

Consider an arbitrary realization by legal single-spoke moves. Fix all coordinates constant on the component. Eliminate them from the clauses. Work in flip coordinates relative to any root word, so every clause forbids either (1,1) (conflict) or a mixed word (implication); there are no active unary restrictions.

The component is exactly the solution family of its remaining clauses: any word satisfying them is reachable from the zero word by flipping its 1-bits in reverse implication order. Indeed any directed implication cycle on distinct active variables would require them to move together and make them frozen in the component. In the remaining DAG a target's prerequisite closure is feasible, and every prefix taken in prerequisite order has no conflicts because the target has none. Every active variable can individually be one somewhere, so the implication closure of a single bit never contains a conflict. Consequently if j forces i in all words, there must be an implication path from j to i. A cover relation demands an actual explicit clause edge. Likewise if i,j conflict, take the union of their individual prerequisite closures; the union is closed, so some actual conflict clause blocks it. A minimal conflicting pair must therefore itself be an explicit edge. Thus K(S) is a subgraph of the physical spoke interaction graph after deleting fixed variables.

In a K4-free host the interaction graph is triangle-free. In its Cartesian-product description, any triangle lies in a single row or column: steps changing both coordinates would need at least four moves to return. A row triangle is three pairwise adjacent exterior neighbors of one center (a K4 in the host), and a column triangle is its dual. Therefore K(S) is triangle-free.

In actual spoke colors every constraint forbids one equal-bit word. In flip coordinates the old root word supplies the a_i. A mixed forbidden word (cover) requires opposite old bits; a conflict requires equal old bits. This proves the parity condition.

## Sufficiency

Use K(S) as the frozen base and attach one cone apex. Give spoke i the actual color a_i XOR x_i. For each cover edge, freeze the base color equal to the common actual color at the two endpoints in the prohibited assignment (x_i,x_j)=(0,1) or (1,0), as appropriate. For each conflict edge, freeze it to 1−a_i=1−a_j, which forbids x_i=x_j=1. There is no base triangle because K is triangle-free. Each cone triangle enforces exactly one required clause. Hence the legal words are precisely S. By assumption S is connected; this is the entire component.

The cycle parity criterion is equivalent to solvability of the gauge by summing along a spanning forest, then checking each fundamental cycle.

## Metric and tournament meaning

Each frozen component is median: it is isometric in the cube by the SCC/reverse-order theorem; the coordinate majority of any three words satisfies every binary clause and agrees on all frozen bits, hence lies in the same component. Thus the median is unique. Moreover, the interval between two words can be read as the lattice of order ideals of the prerequisite poset on their changed bits, with the direction gauged at the first endpoint. If a step forbids simultaneous 1-bits in the new coordinates both cannot change in the target; only implication constraints remain on the differing bits. Shortest legal orders are exactly the linear extensions of that poset, each edge changed once.

The converse theorem above also holds for an abstract finite median graph in its hyperplane embedding: every nonconstant coordinate of an isometric cube embedding is determined by a graph edge it changes, since the two halves are exactly the vertices closer to one endpoint or the other. Thus an isometric embedding has no freedom besides permutation and complement of active coordinates. Extra fixed bits do not bypass either obstruction.

This distinguishes the tournament parent-copy universality theorem from physical K4-free frozen palettes. The three-leaf star K1,3 with words 000,100,010,001 is a median graph, but its canonical graph is the all-conflict K3, impossible here. Even a triangle-free canonical graph is insufficient: the family
    0000,0100,1100,0010,0001,0101
is a square with two pendant leaves at adjacent corners; its four coordinate constraints are a⇒b and conflicts bc,cd,da. The conflict ac is implied and not minimal. Its canonical graph is C4 with ONE cover edge, so the required gauge fails. The graph too is median (it is a square with trees attached), yet cannot be an exact frozen-spoke component of any K4-free host. Conversely the independent-set family of a C5 has all conflict edges, passes the parity test, and realizes a nonbipartite physical link with a median reconfiguration component. Neither graph-theoretic bipartiteness of the median itself nor of the base alone describes this distinction.

## Three archive bridges

- [Every finite median graph is an exact tournament parent-copy fibre](https://github.com/eliottcassidy2000/math/commit/f8d2e06670543ab99f5323a4fc6d600be0b16e14): the broader tournament compiler realizes either forbidden word independently. The physical cone restricts the allowed gauge and the necessary constraint graph; the above two small counterexamples are exactly where the universality splits.
- [Diamond edit orders and distributive posets/square tableaux](https://github.com/eliottcassidy2000/math/commit/2a6cd88e6e22d0b9e022209925a479f7b0989fc0): the same distinction between independent edit coordinates and prerequisite order becomes literal in all frozen palette intervals.
- [Moser fibbinary partial-cube carrier](https://github.com/eliottcassidy2000/math/commit/bdd99dd2cb739d699fc630c6083ebf5f1c6e8200): no-consecutive-ones on a path is the all-conflict example. Replacing the path with its canonical conflict and order-cover graph yields precisely the two new geometric obstructions.

The theorem allows a physical realization test of proposed tournament metagraph fibres rather than treating every cube-like or median structure as automatically a K4-free repair space.
