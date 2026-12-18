# Exact two- and three-link fault frontiers for aligned Witt reports

18 December 2026. In the degree-6,10,15 network of [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/0581cb704fbf5cca2b38aea003d1ee95db84827e/abstract-concepts/witt-aligned-frobenius-vertex-erasure-link-fault-frontier.md), a successful surviving component must contain all three degrees. This note takes the shared minimum slot count through the next two fault budgets. By [Weil's overlap distance](https://github.com/eliottcassidy2000/math/blob/d5ed33074eec8b4869af6bc645ccbd9cc63e42b7/research/weil-witt-aligned-frobenius-cycle-overlaps-exact-distance.md), a budget t of adversarial link deletions also prices b wrong and r erased overlap tables when 2b+r=t, with the vertex erasures known. Only cycle types, not a coherent generator, are recovered.

Let k=s+1, where at most s named vertex reports may be erased; use exactly k slots of each of the three types A,B,C. For k≥2 the exact link budgets are

| Link deletion budget t | Minimum links |
|---:|---:|
| 0 | 2k (previous result) |
| 1 | 3k (previous result) |
| 2 | ceil(9k/2) |
| 3 | 6k |

At precisely this slot budget, feasibility at **any** t is equivalent to t≤2k−1.

## A usable lower bound and feasibility

Fix a vertex v and delete the other k−1 reports of its type. Every surviving tricolor component must contain v. If v has at most t cross-type neighbors, deleting its incident surviving links defeats recovery. Thus every vertex must have cross-type degree ≥t+1. Summing gives at least ceil(3k(t+1)/2) links, and since a vertex has only 2k potential cross-type neighbors, t≤2k−1 is necessary.

For sufficiency of that entire range, take the complete tripartite graph. With a,b,c surviving counts, the least number of edge deletions that destroys all tricolor components is min(a(b+c),b(a+c),c(a+b)). To see this, assign each vertex the name of a type missing from its target component. It can be assigned either of the other two names. Keeping edges within names cannot produce a tricolor component. The number of kept edges is linear in the allocation of each of the three types with the others fixed. Hence some maximizing allocation places each type entirely at one allowable name. At most one pair of types can then share a name, so at most max(ab,ac,bc) edges remain. It is attained by separating the third shore. After s deletions, let a be the smallest count. Then a(b+c)≥a(2k+1−a)≥2k. This proves feasibility. With k=1, a triangle already gives the maximum fault budget one.

## Exact constructions at the next two fault budgets

Use balanced blocks with two or three vertices of each type. Whenever their size parameters sum to k, under k−1 arbitrary vertex erasures some block of parameter m loses at most m−1 reports. That block must withstand all t link erasures, irrespective of what happened elsewhere. Thus local witnesses tile without losing the joint fault guarantee.

The following small witnesses suffice. Within each block label A first, B next, C last, starting at zero.

- For t=2, m=2: in the complete tripartite graph omit edges (0,2),(1,4),(3,5). There are nine links.
- For t=2, m=3: take the cycle 0,3,6,1,4,7,2,5,8,0 and add (0,4),(0,5),(1,8),(2,6),(3,7). There are fourteen links.
- For t=3, m=2: the complete tripartite graph has twelve links.
- For t=3, m=3: in the complete tripartite graph omit the three triangles (i,i+3,i+6) for i=0,1,2. There are eighteen links.

[Exact four-block replay](https://github.com/eliottcassidy2000/math/blob/a578a29310800008d4f754dc480a3af8bf2d7607/research/witt-overlap-two-three-link-fault-block-replay.js) checks every m−1 vertex erasure. It then gives each surviving vertex either of its two other type names and counts links crossing the names. As in the complete-graph argument, this is exactly the fewest links to delete: every remaining component can be labeled by a missing type, and every labeling can be realized by deleting precisely its crossing links. The four distances are respectively 3,3,4,4. Checking the maximum vertex budget suffices since the failure property is preserved by additional vertex deletions before exhausting that budget.

Every even k is tiled by m=2 blocks, and every odd k≥3 is tiled by one m=3 block and the rest m=2. For t=2 this uses ceil(9k/2) edges and for t=3 it uses 6k, matching the lower bound. In particular a single arbitrary wrong overlap needs the t=2 network, not the one-link-erasure network. This proves optima at the minimum slot budget not a classification of all optimal graphs for t≥2, and it does not make claims for unknown bad vertex reports, coherent Frobenius transport, or arithmetic descent.
