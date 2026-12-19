# Two-port shared-class books when the other port divides its shore

This answers a subcase of [the one-port shared-class clock](hadamard-erdos-600-1033-shared-class-one-port-clock.md). The result is for a tripartite template, not unrestricted Erdős #600 or #1033.

Let independent shores A,B,C have sizes a,b,c, with b≥2 and B×C complete. Each A-vertex chooses exactly two distinct B-neighbors and t distinct C-neighbors, where t divides c. Then the minimum largest book is
```
max(2,t, ceil(2 ceil(at/c)/b)).
```
A fill supporting every edge by a triangle exists iff 2 floor(at/c)≥b, and the same construction simultaneously attains optimal books and coverage whenever coverage is possible.

For the lower bounds write m_j for the number of A-neighbors of one C-vertex. Some column has m_j≥ceil(at/c), and its total BC codegree is 2m_j. Some column has m_j≤floor(at/c); to support all its BC edges its total must be at least b. AB and AC codegrees are always t and 2, respectively.

Partition C into c/t groups of t columns. Allocate the a A-vertices to those groups as evenly as possible, and give each vertex every C-neighbor in its group. Process the groups consecutively on one unrestarted loop of the b B-names. Each A-vertex takes the next *two* consecutive names, then advances the clock by two. No pair repeats a name internally since b≥2. For each C-column in a group of h rows the BC codegrees are floor(2h/b) or ceil(2h/b); over all rows the degrees into A on B are floor(2a/b) or ceil(2a/b). The C-column degrees are floor(at/c) or ceil(at/c). Thus all stated maxima and coverage follow, with no requirement that b be even.

Write D0=b+c+2+t. Every triangle has degree sum D0+n_i+m_j, where n_i,m_j are the A-degrees of its B and C sites. Averaging over the 2at triangles gives at least D0+2a/b+at/c, by summing n_i² and m_j² separately. The single loop therefore puts the maximum within one of optimum; it is exact whenever b divides 2a or c divides at. The unresolved one-unit cases ask whether the high B and high C degrees can avoid one another without breaking the book optimum or coverage. For general t not dividing c the packet construction no longer keeps the exact column budgets.
