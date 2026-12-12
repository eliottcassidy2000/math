# Three minimal obstructions to one-spoke extension of a five-vertex link

**Finite exact classification, not a resolution of Erdős #151.** In a five-vertex partial red/blue edge coloring with no monochromatic triangle, add a vertex adjacent to all five and try coloring its five spokes without making a monochromatic triangle. Missing link edges stay missing. There are exactly three deletion-minimal obstructions up to relabeling and global color reversal:

| Type | Red edges | Blue edges | Labeled minimal instances |
|---|---|---|---:|
| Alternating K4 | 01, 02, 13, 23 | 03, 12 | 30 |
| Seven-edge obstruction | 01, 02, 14, 23 | 03, 04, 12 | 120 |
| Opposite bowtie | 01, 14, 23 | 04, 12, 13 | 30 |

The seven-edge type is [Kaczynski's counterexample to the bowtie-only claim](https://github.com/eliottcassidy2000/math/commit/8930631b830c11e0d39fe1dd2cabcb5ebae22372). In the K4-free lane only the last two survive. All three have at least two underlying triangles, so a link with at most one triangle always extends, consistent with [the order-36 argument](https://github.com/eliottcassidy2000/each-problem/blob/99835a0e205b380b9eefa864646f7a4e75b9a896/erdos-151/order-36-disjoint-clique-seams.md). The marked-link test still does not produce a common exterior coloring for multiple links.

## Exhaustive certificate

An old colored edge uv forbids exactly one assignment to the two new spokes at u and v: both cannot have the old color. This uses all triangles involving the new vertex. Edges within the link are required to have no monochromatic triangle before this test. Nonextendibility is monotone under adding colored old edges, so a bad valid state is deletion-minimal exactly when all its immediate single-edge deletions extend. Each deletion has a lower base-3 code and remains valid. The following dependency-free Python enumerates the edges in lexicographic order, uses 0 for absent, 1 for red and 2 for blue, tests all 32 possible spoke colorings, and quotients by all 120 relabelings and reversal.

```python
from collections import Counter
from itertools import combinations, permutations

E = list(combinations(range(5), 2))
I = {e:i for i,e in enumerate(E)}
P = [3**i for i in range(len(E))]
T = [[I[e] for e in combinations(t,2)] for t in combinations(range(5),3)]
A = [[(m>>u&1) + 1 == (m>>v&1) + 1 and (m>>u&1)+1 or 0
      for u,v in E] for m in range(32)]
maps = [[I[tuple(sorted((p[u],p[v])))] for u,v in E]
        for p in permutations(range(5))]
nonext = set()
counts = Counter()
valid = 0

for z in range(3**10):
    a = [z//q%3 for q in P]
    if any(a[i] and a[i] == a[j] == a[k] for i,j,k in T):
        continue
    valid += 1
    if any(not any(t and t == x for t,x in zip(tint,a)) for tint in A):
        continue
    nonext.add(z)
    if any(x and z-x*P[i] in nonext for i,x in enumerate(a)):
        continue
    code = min(sum((3-x if flip and x else x)*P[p[i]]
                   for i,x in enumerate(a))
               for p in maps for flip in (False,True))
    counts[code] += 1

assert (valid, len(nonext), sum(counts.values())) == (29197, 2112, 180)
assert counts == {2614:30, 3154:120, 3619:30}
```

The replay arithmetic was verified independently with direct JavaScript enumeration of all 59,049 link states using the same constraints and symmetries. The code can also be used as a direct clause checker instead of invoking a larger edge-coloring search.
