# Erdős #151: fuse internal closure blocks and external emission slots

Combine [Shannon's arbitrary-seed internal closure bank](https://github.com/eliottcassidy2000/math/blob/53600be77e51cd11044b5c3c202b8f373a404d05/research/shannon-erdos151-seed-geometry-direct-sum-receiver.md) with [the arbitrary seeded block SDR and physical short-cycle repair](https://github.com/eliottcassidy2000/math/commit/2819265821dd7caaa9c2b45c56c88885ff20a21c). The result removes the forest restriction on external emissions while keeping genuine internal chord capacity. It is a sufficient certificate for #151, not a universal proof.

## Two-shore Hall theorem

Let G be a finite host graph with a partition into disjoint vertex blocks B. Let S be any triangle-free subgraph using only intrablock edges. Consider its unhit original nontrivial maximal cliques C. Within each block, keep candidate new internal edges whose endpoints have no common neighbor in S. Partition these candidates into internal receiver classes so that any two candidates forming a triangle with a seed edge are in the same class; any triangle of three candidates has at least two in the same class. One may construct this partition by unioning the first kind of pair and then merging two classes of each rainbow triangle. The classes need not exhaust the internal host edges.

There are two disjoint kinds of capacity-one slot:
1. Each internal receiver class, available to C when it contains a candidate edge of C.
2. One external-emitter slot for each host block, available to C when C meets that block and at least one other block.

For a set X of original unhit cliques, write b(X) for the number of internal receiver classes touched and e(X) for the number of external-emitter blocks touched by eligible crossing cliques. Then the exact slot-bank feasibility test is

    b(X)+e(X) >= |X| for every X.

If it holds, there is a triangle-free selector extending S and hitting every original nontrivial maximal clique.

Proof. Ordinary Hall matches each demand to a distinct slot. First add one internal candidate for each demand assigned an internal class. No triangle can be created: one new edge in a triangle violates common-neighbor admissibility, two or three violate the class conditions, and all additions are intrablock. Remaining unhit matched demands are assigned to distinct external blocks, each meets at least two original blocks. Apply the seeded-block SDR theorem (whose proof uses maximality in the original host, not maximality after seed addition) to this subfamily and the expanded seed. That theorem repairs any quotient two- or three-cycle with actual endpoint choices. Unassigned external slots are allowed. All originally hit cliques remain hit and all initially matched demands are now hit. This is why the external bank can use e(X) instead of graphic rank: a quotient loop of length three need not lift to a physical triangle.

More generally, if d=max_X (|X|-b(X)-e(X)), a maximum slot matching misses exactly d demands. As above hit all matched demands. Choose one original vertex from each missed maximal clique (possibly the same vertex for several), delete their union U, and take an independent set of the resulting triangle-free selector on V\U. It has size at least H(n-|U|)>=H(n-d), and avoids every original nontrivial maximal clique. Private-pair cliques can always be postponed; omit such demands from the slot test and add their private edges at the end only if still unhit.

The test is exact for slot assignments, sufficient rather than necessary for arbitrary selectors. Unlike the external graphic-bank rank, it prices the actual maximality-safe sink cycle, not a fictitious prohibition of every quotient cycle.

## Strict ten-vertex fixture

Block A={0,1,2,3,4,5} is the octahedron K_(2,2,2) (opposite pairs 01,23,45). Block B={6,7}, block C={8,9}. Internal seed consists of A's spanning path 5-0-2-4-1-3 together with 67,89. Add precisely the following cross-block host edges: 19,16,79. They are all maximal edges, since there is no triangle involving cross-block edges.

There are precisely two unhit internal maximal triangles {0,3,4} and {1,2,5}. Use chord 03 and chord 15 as separate internal receiver classes (both close five-cycles, are disjoint, and cannot create a triangle with the path). The three cross maximal edges 19,16,79 take the external slots A,B,C, respectively. The resulting external quotient is a directed three-cycle A→C→B→A if one maps the emitting blocks following their menu, or A→C→B→A for the obvious assignments: 19 emitted from A, 79 from C, 16 from B. It has distinct endpoint choices at B and hence no physical triangle. The 5 original missed cliques are all hit.

The previous forest-bank certificate fails on the family of the three cross edges: its graphic rank is only two. The purely external block SDR fails on the two intrablock triangles. The combined slot certificate succeeds even though neither constituent bank suffices for the fixed seed and partition. This is a concrete gain, not just renaming Hall's theorem.

The next step in the partial-pinch branch is to use the actual normalized triangular modules and surviving red seed components to build these two classes of slots, then analyze a minimal deficient demand family by physical low-page geometry. The fully pinched branch has just been eliminated by the separate named-stub closure; no assertion about partially pinched degree-nine cores is made here.
