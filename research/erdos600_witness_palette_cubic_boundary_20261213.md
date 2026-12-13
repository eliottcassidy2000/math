# Erdős #600: a large palette matching forces a cubic outside boundary

Start with [the witness-kernel atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/42c7534bfbcae4117181c10b8dfbfa23819c342a)
and [Hardy's witness-palette matching bound](https://github.com/eliottcassidy2000/math/commit/ea9e9f51bf4923e11bc5c1333cb4c93921fd23c0).
This combines the bounded induced-matching switch with an independent
degree transfer to its old triangle tips.

Let every edge of G have exactly one triangle page, let n be its
vertex count and g=F₂(n)−e(G) its deficit from the cap-two extremum.
Fix x and W⊂N(x), and put U={y≠x : xy absent, N(x)∩N(y)⊂W}, with
inclusion allowing equality. Put H=G[U] and s=floor((g+3|W|)/2).
If H has a matching of size m and
m≥max(16s(g+2),96s²), with s>0 and m>0, then:
- at least m²/(4s²) distinct vertices of G have degree at least m/(24s);
- at least m³/(768s³) distinct edges of G have an endpoint outside U.

Thus at bounded gap and palette, a large internal matching demands
a cubic number of ambient boundary or exterior edges. No restriction
on the degrees or membership in U of its old triangle tips is needed.

## Degree transfer

For every ordered edge ab, delete every old triangle containing a,
with cost 3d(a)/2. No other triangle loses any edge since each edge
has exactly one page. Before deletion, N(b) was paired into a matching;
its pair containing a was {a,c} for the unique common neighbor c.
The other pairs are untouched. Add spokes ay for every
y∈N(b) outside {a,c}. Now the pages of the new spokes are exactly
the untouched matched edges in N(b): a had no remaining old spokes
and every added endpoint lies in that matching. Old pair edges gain
one page and no other old edge changes page count. The same-order
gain is d(b)−2−3d(a)/2. Hence

    d(b) ≤ (3/2)d(a)+g+2.

The inequality also applies when the two endpoints are interchanged.

## Transfer from a large internal matching to its tip set

Hardy's switch proves every induced matching in H has size at most s.
Write Q for the endpoints of an m-matching. On the m matched pairs
make the conflict graph, with adjacency when a cross edge is present
in H[Q]. Its independent sets have size at most s, and Turán on the
complement gives e(H[Q])≥m/2+m²/(2s).

Call a vertex of Q high if its degree within Q is at least m/(8s).
Deleting edges touching the other vertices loses at most
2m·m/(8s)=m²/(4s). At least m²/(4s) high-high edges remain.
For any tip t, the edges in H supported by t form an induced matching
because the link N(t) is a matching. Thus each tip supports at
most s of the high-high edges. There are at least m²/(4s²) distinct
tips in the set T. Each is adjacent to a high endpoint b, so degree
transfer and m≥16s(g+2) give d(t)≥m/(24s).

Moreover at most s pairs of the full link N(t) can have both vertices
in U (they would be supported edges in H). Every other pair supplies
a distinct neighbor outside U. So |N(t)\U|≥d(t)/2−s≥m/(96s)
by m≥96s². Summing over T counts every edge at most twice, and
proves at least m³/(768s³) exterior-or-boundary edges by this direct
count.

**Scope.** This is a boundary requirement, not the full conjecture;
an independent palette class is not addressed. The useful next
test is whether extremality can stop the forced outside incidences
from all reusing dense high-codegree partners.
