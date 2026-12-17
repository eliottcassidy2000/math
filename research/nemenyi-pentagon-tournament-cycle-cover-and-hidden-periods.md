# Every arc can pass a directed triangle and still hide global transport

## The actual archive connection

* [November's fixed-net stress atlas](../05-knowledge/results/five_stress_connection_atlas_20261112/STRESS.md) separates chart, stress amplitude and pressure. [The injective three-hole example](nemenyi-three-hole-pressure-period-rank.md) then makes the distinction sharp: one globally valid isothermal coordinate, three independent pressure periods. [Joint Airy–displacement descent](nemenyi-joint-airy-displacement-two-loop-certificate.md) also shows why one has to name the observable: its two-loop certificate concerns particular moment equations, not arbitrary loop transport.
* [December's conductor pentagon](../05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md) supplies literal Airy probes for the parabolic pressure and golden deviator branches. Its five bracketings preserve the ordered intermediate states, even where endpoint-only elimination is singular. [The extra clock digit](nemenyi-mac-lane-conductor-refinement-gauge-depth.md) trivializes the specific carry associator without trivializing the physical return.
* [The registered tiling and arithmetic tensor archive](braid-transport-arithmetic-tensor-geometry-archive-concordance.md) supplies composition on named ports (fiber products before counting). The [marked endpoint-fiber braid calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/f87fa7147d57e55438bf08c863e5f1fedcbbbef8/research/braid-endpoint-fiber-exact-prime-power-return.md) supplies the noncommuting counterpart: identical total transport need not fix its marked factorization. These are related gluing operations, not identifications of the physical, categorical and arithmetic models.

A tournament can now locate exactly where the three tests part company. Give each arc an invertible transport; walking backwards uses its inverse. Directed triangle flatness means the three maps around each *directed* triangle multiply to the identity. It imposes no relation for a transitive triple, which instead compares a two-edge detour with a direct edge. Keeping the middle port gives the Mac Lane associators by reassociating the same ordered records, regardless of these return values. An additive period is the special case of a translation group, as in the pressure example.

## An all-arc-covered countermodel, and an exact repair

Let X(T) be the underlying complete graph with a 2-cell attached only to each directed triangle of T. Invertible group-valued transports with flat directed triangles are connections on X(T); fixing vertex gauges along a tree identifies their free choices with the images of generators of its fundamental group. The inverse convention matters on transitive tests.

For a cyclic substitution T=C3(T1,T2,T3), put all edges from block 1 to 2, 2 to 3, 3 to 1. Write n_i for the nonzero block sizes, n for their sum. The cross-block subcomplex is the join of three discrete vertex sets; its faces are exactly triples with one vertex in each block. It is simply connected: the join of the first two is a connected complete bipartite graph, and the third block adds one cone over it per vertex. Van Kampen applies as each cone is added along the same connected base.

No directed triangle touches exactly two blocks. Each X(T_i) therefore attaches to that cross-block subcomplex only along its n_i vertices. Collapsing the connected simply connected cross subcomplex does not change the fundamental group (equivalently apply van Kampen using its cone). In each block identifying its n_i vertices adds a free factor of rank n_i−1. One proof is to connect the n_i vertices to a new apex by a tree before collapsing; one of those edges attaches the new vertex, each remaining edge adds a free loop. Thus

    π1 X(T) = (∗_i π1 X(T_i)) ∗ F_(n−3).

If the three blocks already have all their arcs on directed triangles, so does T, since every cross arc lies in a cross triangle. Put T_0 equal to one vertex and iterate T_d=C3(T_(d−1),T_(d−1),T_(d−1)). This is a vertex-transitive tournament: cyclically rotate the top blocks and use the independently transitive automorphisms within each block. Its fundamental group is free of rank

    D_d = 3 D_(d−1)+3^d−3 = d·3^d − 3(3^d−1)/2.

At 9, 27 and 81 vertices the independent hidden periods number 6, 42 and 204. The smaller unequal substitution C3(C3,1,1) gives two independent free periods on five vertices; all ten arcs participate in directed triangles. Assigning two noncommuting transports to its two free generators shows that this is not merely an additive artifact.

An *explicit minimum* repair adds exactly D_d transitive triangle tests. At each node of the recursion choose a spanning tree of the complete graph inside each child block and a named witness vertex in the next block. For each tree edge u→v require that u→v→w and u→w agree. At that node cross-block flatness permits a gauge making all the cross maps identity. Those tests then force the internal tree maps identity, removing precisely the n_i−1 extra generators. Recurse on the child; once its internal connection is trivial up to gauge, and its tree is already identity, the gauge must be constant, so every edge map is identity in the parent's gauge. The total cost obeys the same recurrence. For minimality, additive real transport already has D_d independent periods after directed checks and gauge, and one transitive-triangle test contributes at most one scalar equation. For the 5-vertex variant two tests on a spanning tree in the 3-block suffice.

The arithmetic register can use the integral matrices U(a)=I+aE_12: multiplication adds a, and U(a) modulo p^N reveals exactly a modulo p^N at its marked mixed entry. Consequently the same repair reads all independent additive p-adic periods without silently choosing a different lift at a finer depth. One can formally place the three actual pressure periods of the isothermal example in three of the six slots at order 9, after fixing loop generators. This is a period transport encoding, **not** a planar embedding of the tournament or a construction of absolute shtukas. Likewise a contracting tensor can implement the compositions without settling the loop test.

## Independent binary check

Enumerate triples in the order-3^d tournament, orient a pair by its first differing ternary digit, and eliminate their directed-triangle boundary rows over F2. The reported tuple is (vertices, arcs, triangle rows, rank, hidden rank, covered arcs):

    3     3       1     1     0     3
    9    36      30    22     6    36
    27  351     819   283    42   351
    81 3240   22140  2956   204  3240

The group argument, not this binary check, establishes integral and noncommuting transport. The distinction is operational: coherence says *how* to glue, an isothermal chart says *what can be normalized locally*, and the transitive detour bank says *which global returns still need testing*.
