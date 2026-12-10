# Five-step gain fibers force a cubic field-alphabet bound for Moore graphs

December 10, 2026. Improves the [fiber-specific Moore cover bound](harmonic_moore_gain_cover_maximum_fiber_alphabet_bound_20261210.md) in higher degree. One layer past the collision-free trees, some walks can coincide in the lift, but never three of the relevant walks. The new constraint is cubic in the Moore degree rather than quadratic.

Let \(G\) be a diameter-two Moore graph of degree \(d\), and label its oriented edges by inverse-paired gains in \(\mathbb F_q^\times\) with no simple cycle of gain 1. This is the gain condition of the augmented bicircular field representation. Then
\[
 q-2 \ \ge\ \frac{(d-1)^2(d-2)}{2}.
\]
For Hoffman–Singleton (\(d=7\)) this forces \(q\ge92\), so the first eligible prime power is **97**. For hypothetical degree 57 it forces \(q\ge86242\), and the first eligible prime power is **86243**. These are necessary conditions only. The latter integer is prime by trial division by primes up to 293; its predecessor is \(2\cdot13\cdot31\cdot107\). At degree 3 the earlier fiber and exact finite-search bounds are stronger.

## Equal gains can use a sheet at most twice

Fix adjacent vertices \(s,t\), and consider all oriented nonbacktracking walks of length five from \(s\) to \(t\). They are simple: any repeated vertex would make a cycle of length at least five and consume the entire path, contradicting \(s\ne t\). They avoid the edge \(st\), so adjoining that edge gives a simple six-cycle. Hence their gains all differ from the gain of the direct edge; only \(q-2\) sheet addresses are available.

Take two distinct five-paths with equal gain. They cannot share the first edge: removing a shared first edge would produce distinct equal-gain paths of length four, whose closed difference can be reduced to a nontrivial cyclically nonbacktracking balanced walk of length at most eight. Such a walk is impossible by the girth-ten cover argument (or directly by the simple-cycle gain condition and base girth five). If the reduced closed word were trivial, the two original simple paths between the same endpoints would be identical, since reduced walks in a graph have unique edge words under backtrack cancellation. The same reasoning forbids a common last edge. They must share an internal vertex; otherwise their difference is a simple balanced ten-cycle, which the assumption excludes.

At a shared internal vertex, let the two prefix lengths be \(i,j\). If \(i+j<5\), the prefixes must be identical, since distinct simple paths to a common endpoint yield a cycle of length at most their total length, and the base has girth five. That would give the forbidden common first edge. The suffix lengths likewise sum to at least 5. Their combined total is 10, so \(i+j=5\). The possibilities \(i,j=1,4\) or \(4,1\) would make the shared vertex adjacent to both \(s\) and \(t\), forming a triangle. Thus their shared vertex is position 2 on one path and position 3 on the other, with the start indexed by 0.

Mark each path by its directed middle edge, from position 2 to position 3. Within an equal-gain class any two such ordered edges have the head of one equal to the tail of the other. Two opposite edges of a 2-cycle leave no third compatible ordered edge without a loop. Otherwise three pairwise compatible ordered edges would form a directed triangle: their tails are distinct, their heads are distinct, and each edge has to meet both of the others head-to-tail, so their three contacts close up. The base is triangle-free. Thus each gain class has size at most two.

## Count the five-paths exactly

Use the nonbacktracking matrices \(P_t\) and Moore relation from the fiber bound. They give
\[
 P_2=-I-A+J,\qquad P_3=(d-1)P_2,\qquad
 P_4=(d-1)(A-I)P_2.
\]
One further recurrence yields
\[
 P_5=2(d-1)^2I+(d-1)^2(d-2)J,
\]
using \(A^2=(d-1)I-A+J\) and \(AJ=dJ\). Hence the number of five-paths between the adjacent endpoints is \((d-1)^2(d-2)\). The capacity of each gain fiber and the excluded direct-edge address give the bound. The argument exploits the geometry of the shared middle edges, rather than applying a global average to the lifted graph.
