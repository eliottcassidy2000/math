# The ternary-zero endpoint is balanced induced bipartite deletion

Extend [Riemann's Petersen two-prime frontier](riemann-wired-cubic-petersen-joint-prime-frontier.md) for the cubic exact-cover board. In a simple cubic graph G with N vertices, let b(G) be the greatest size of two disjoint, equally sized independent sets. Then the least possible binary loss among allocations with **zero ternary loss** is
```
V2 | V3=0 = N - 2 b(G).
```
In particular this endpoint is exactly the minimum number of vertices to delete so that the remaining induced graph has a balanced bipartition. If t is the ordinary odd-cycle transversal number, then
```
t <= V2 | V3=0 <= t + floor(t/3).
```
The right inequality is attained by Petersen.

## Exact orientation dictionary

An element placement orients every edge to the endpoint receiving that element. Let n_i be the indegree counts, and e=N/2−n_0 the cover excess. The [joint frontier for fixed placements](moonshine-four-leg-exact-binary-ternary-frontier.md) says the valuation pairs on the frontier are (e+u,e−u) with max(0,n_1−e)<=u<=min(e,n_1). A ternary-zero read therefore exists exactly when n_1>=e and its minimum binary loss is then 2e. The cubic degree sum identities give 3e=2n_1+n_2 and n_1−n_2=3(n_3−n_0). Thus this is exactly the orientation condition “at least as many sinks as sources.” Sources and sinks are disjoint independent sets, so an orientation with this condition has at most b(G) sources.

Conversely choose disjoint independent sets I,J each of size b(G). Prescribe all edges out of I and all edges into J; the two prescriptions agree on edges between them. Complete arbitrarily elsewhere. Both the source and the sink counts are at least b(G). Reverse all edges if sources outnumber sinks. After that the source count is the smaller of the two and is at least b(G), hence exactly b(G) by the preceding bound. This reversal avoids any need to forbid accidental extra sources while extending the prescribed edges.

## Ordinary deletion is within a factor 4/3

Take a minimum odd-cycle transversal D, |D|=t, and any bipartition (A,B) of G−D. Every d in D must see both colors, or one could put it back in the opposite color, contradicting minimality. Since its degree is three, its numbers of neighbors in A and B differ by at most one. Cubic degree counting on the two shores gives
```
3(|A|-|B|) = edges(A,D)-edges(B,D).
```
Consequently ||A|−|B||<=floor(t/3). Delete that many vertices from the larger shore to balance. The lower bound is immediate from forgetting balance. This argument uses minimum (in fact inclusion-minimal) deletion; an arbitrary deletion set may fail the both-colors requirement.

For Petersen, maximum independent sets have size four and are the five stars in the disjoint-pair representation, so two size-four independent sets cannot be disjoint. The complement of one star consists of three disjoint edges and supplies a disjoint independent set of size three. Thus t=3 and b=3, and balanced deletion costs 4. The joint frontier is still needed for intermediate binary–ternary tradeoffs; this formula determines the ternary-zero axis endpoint only. It does not identify a VOA contraction or imply the constant-cap conjecture in Erdős #600.
