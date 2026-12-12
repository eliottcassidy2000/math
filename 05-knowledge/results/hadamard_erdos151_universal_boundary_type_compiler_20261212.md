# Erdős #151: the universal attachment question is exactly a finite type test

The [nine-boundary theorem](https://github.com/eliottcassidy2000/math/blob/ac5a911f35be37d40b5b1d1c1eb7a89518562aa3/05-knowledge/results/hadamard_erdos151_nine_triangle_boundary_join_repair_20261212.md) needed a different repair at the boundary K_(3,3,3): assign spokes from their full neighborhood, and decide an exterior edge from both spoke packets. The separation between a local certificate and a large extension can now be made exact. This tests the nonmonochromatic edge-coloring route to [#151](https://conjectures.io/problems/erdos151-erdos-151), not #151 itself.

Fix a K4-free boundary H on a labeled set S of s vertices. The following are equivalent:

1. Every K4-free extension G inducing H on S and inducing a triangle-free graph off S admits a red/blue edge-coloring with no monochromatic triangle.
2. The finite marked-type test below is feasible.

Moreover an infeasible test has a K4-free extension with a triangle-free exterior of at most 2^(17s+24) vertices that actually arrows a monochromatic triangle. The bound is only for a finite witness; construction size is not optimized.

## The test

A legal type U is any subset of S such that H[U] is triangle-free (the allowed neighborhood of one exterior vertex). Two types U,V are compatible if H[U∩V] has no edge (the allowed shared boundary of an exterior edge). A type can pair with itself exactly when it is independent.

Choose colors for the boundary edges, with every H triangle nonmonochromatic. For every legal U choose one spoke vector c_U∈{red,blue}^U. Require:

- For each boundary edge ab inside U, its color and c_U(a),c_U(b) are not all equal.
- For every compatible pair U,V, it is not the case that both of the following sets are nonempty: common vertices where both c_U,c_V are red; common vertices where both are blue.

In particular a spoke vector on an independent type must be constant, by the self-pair test. This is a concrete extra condition on candidate universal compilers. Conditions on boundary colors and individual types alone miss it.

Sufficiency is literal: color every exterior star of type U by c_U. An exterior edge can be given either color as long as that color is not common to both spokes at some common boundary vertex. The compatibility test says both colors cannot be forbidden. There are no exterior triangles, and the other triangle checks were included. Thus this is a finite exact marked packet whose size is a function only of s, even for unbounded exteriors. For example, the join rule assigns red to exactly the independent-side spokes of a mixed type and blue otherwise; its K4 argument is precisely the opposite-color common-spoke test.

## Why an arbitrary extension cannot evade an impossible type test

Make a block of N vertices for each of the k≤2^s legal neighborhood types, each joined to its prescribed boundary vertices. Between exterior vertices of compatible types (including within a self-compatible type), add each allowed edge independently with probability p=N^(−3/4). Never use other exterior edges. Put N=2^(16s+24) and L=N/2^(s+1).

There is a realization with both of these properties:
- At most N/2 exterior vertices need deletion to make the exterior triangle-free. Indeed the expected triangle count is at most k³ N^(3/4)/6, and Markov gives probability less than 1/4 of having more than N/2 triangles; delete one vertex per original triangle.
- In each two different compatible blocks every pair of L-subsets has a cross edge; in each self-compatible block every L-subset has a within-block edge. For each such test there are at least L²/4 independent allowed edges, because L≥2. There are at most 2 k² 4^N tests. The union bound is therefore 2 k² 4^N exp(−p L²/4)<1/4 at the stated N.

Delete the selected vertices. The surviving blocks have at least N/2 vertices apiece and retain the expansion property. The entire resulting graph is K4-free: a K4 with one exterior vertex violates its type, one with two violates their compatibility, and one with at least three is ruled out by the exterior's triangle-freeness.

Now suppose this single extension has a valid edge coloring. Within each surviving block choose a most frequent spoke vector; at least N/2^(s+1)=L vertices realize it. Read the boundary coloring directly. If the chosen vectors were incompatible at any allowed pair, an edge between the corresponding two frequency classes would have neither color available. For a same-block pair use the internal-edge condition on its majority class. Thus the chosen vectors solve the finite test. Contraposition proves necessity.

The random graph is used to prove existence of one bad attachment if the finite test is impossible; it is not evidence against #151, because an edge color obstruction only blocks this sufficient certificate. The closest analogy is the marked/collapsed distinction from the gluing and CRT work: retaining individual exterior vertices is unnecessary for a universal extension rule, but retaining the exact shared-neighborhood compatibility of their types is indispensable.
