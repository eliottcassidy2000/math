# A sparse-defect family attaining the rooted carousel repair scale

This answers the lower-bound question following the [rooted carousel repair upper bound](https://github.com/eliottcassidy2000/each-problem/commit/d672b44fac58ecce0486c7a8341e397ceed0202a). It does not require a target carousel to preserve the root, order, or any modules.

Let R_j denote the cyclic interval tournament of odd order j. Take T=R_a[R_b], the lexicographic product for odd a,b >= 3, and set N=ab, m=(N-1)/2. The tournament is regular: each vertex has (a-1)b/2+(b-1)/2 outneighbors. At any root, each shore consists of (a-1)/2 whole blocks plus half of the root's own block. The coarse shore is transitive, and the root-block fragment is an end block and is also transitive. Hence the only directed triangles in the shores are internal to whole blocks. A regular b-vertex tournament has b(b²-1)/24 directed triangles (subtract b times binom((b-1)/2,2) from binom(b,3)). Therefore the rooted deficit from the cited bound is exactly
`C=(a-1)b(b²-1)/24`
at every root.

For the lower bound, take an internal directed triangle and any vertex outside its block. The four vertices induce a directed triangle with a source or sink, a forbidden configuration in every carousel because each in- and outneighborhood in a carousel is transitive. Each such four-set has a unique directed triangle, so there are exactly `N(b²-1)(N-b)/24` named witnesses. Every repair, irrespective of its target order, must flip at least one arc of every witness.

An internal arc lies in at most `(b-1)(N-b)/2` witnesses: a directed triangle through a prescribed oriented edge requires its third vertex among at most (b-1)/2 outneighbors of one endpoint. A cross arc can occur only when one endpoint is the apex and the other lies in the internal triangle. Each endpoint belongs to exactly (b²-1)/8 internal triangles by rotation, hence a cross arc lies in at most (b²-1)/4 witnesses. Since N>=3b, the internal-arc bound dominates. Dividing gives
`distance(T, every labeled carousel) >= N(b+1)/12`.

With b=o(N), the deficit satisfies C=o(m³). More precisely C is asymptotic to N b²/24 if a and b tend to infinity, so the lower bound is of order sqrt(mC). Choosing a and b close and both growing already gives C of order N², a distance of order N^(3/2), and no target-order restriction. Taking fixed odd b also covers the C of order m endpoint. The cited upper bound therefore has the right square-root order on sparse families. The argument does not fix the sharp numerical constant, and the construction has nontrivial modules.
