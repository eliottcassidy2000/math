# The nine-flag continuation of the Petersen repair

This extends the [unpaired design](./project-zeros-unpaired-simplex-design-tetrahedron-projective-plane.md) and [Petersen observer](./project-zeros-five-flag-petersen-exact-repair-observer.md). It is about separation of marked rows, not absolute-shtuka descent.

Let (W) be a repaired bank of (2(m-1)) rows on even (mge4) columns: entries are signs, each row and column sums to zero, and (W^TW=2mI-2J). Write (G=WW^T), so (G^2=2mG). Distances are even and (G_{uv}=m-2d(u,v)).

## Rigidity at a half-distance

If every off-diagonal distance is at least (m/2), the matrix (Q=I-G/m) is nonnegative with zero diagonal. Since (G1=0), it is stochastic, and (Q^2=I). A stochastic involution is a permutation: any positive transition (i\to j) requires row (j) to be supported on (i), and then (Q^2e) entrywise forces row (i) to be supported on (j). Here it is a fixed-point-free matching. Thus exactly the antipodal pairs have distance (m); all other distances equal (m/2). Representatives, with the all-ones row, constitute a Hadamard matrix of order (m). Conversely the Hadamard construction produces this distance. In particular, optimal high separation *forces* the complement seam, rather than merely being compatible with it. For (4\mid m), the sharp punctured target (m/2-1) is achievable iff a Hadamard matrix of order (m) exists (round the unpunctured even distance up, and conversely choose any column).

## The forced bad crossings when (m=4k+2), (k\ge1)

The half-distance rigidity and even distances show full distance at most (2k). For any row (u) and any chosen column (j), sum (G_{uv}) over the (m-1) rows (v) on the opposite shore in column (j). The opposite-shore row sum is (-W_{uj}(m e_j-1)) by the column Gram and zero column sums, so the sum of these dot products is (-m). Each dot product is (2\bmod4). If all were negative the sum would be at most (-2(m-1)<-m). Thus *every row* has a cross-shore neighbor with dot product at least 2. Every puncture has minimum distance at most (2k-1). Whenever the full bank attains distance (2k), all its punctures attain (2k-1). With a full optimal bank the cross-shore positives are exactly (+2); if there are (t) then (-m\le4t-2(m-1)), so (t\ge k). The projective-plane matching is the first case (k=1).

## Nine flags: a matching, a signed adjacency, and an Eulerian column graph

At (m=10) the upper bounds are (4) full and (3) punctured, i.e. one unknown wrong bit before or after deletion, without adding checks. Take any full distance-4 bank. For each row the 17 off-diagonal dot products are in ({2,-2,-6,-10}). Their squares sum to 100 from (G^2=20G); subtracting the baseline (17\cdot4) leaves 32. Therefore exactly one is (-6) and none is (-10). The sum is (-10), giving seven (+2)'s and nine (-2)'s. Thus the (-6) pairs form a perfect matching (M); the (+2) graph (A) is 7-regular. In matrix notation (B=A-M) satisfies (B^2+B-6I=2J): use (G=12I-2J+4B), (B1=6\cdot1), and (G^2=20G). In particular a matched pair has precisely three common neighbors in (A).

A matched pair agrees in exactly two columns, once at + and once at − by row balance. Draw an arc from the + agreement to the − agreement. The column sums say this 9-edge loopless multigraph is Eulerian. If column (j) has (total) degree (d_j), exactly (9-d_j) matched pairs cross its shore. An individual row has two close cross-shore rivals plus one more iff its matched partner crosses: sum the nine cross-shore dot products as above. The number of minimum-distance pairs after deletion is therefore (27-d_j). This is a local, named-column repair read: graph degree determines the number of new shortest pairs, not merely the minimum distance.

An explicit bank comes from the normalized Paley matrix of order 20. Index rows and columns by (*,0,1,\ldots,18), set first row/column to +, diagonal of the core to −, and core off-diagonal entry ((i,j)) to the quadratic character of (j-i\bmod19). Delete rows (*,0), retaining the ten columns where those two rows disagreed. The agreement graph is a directed 9-cycle plus one isolated column. The isolated column exposes 27 minimum pairs; each cyclic column exposes 25. The proof does not assert that every optimal 10-column design has this graph.

### Exact replay (Python 3)

```python
from collections import Counter
p = 19
qrs = {x*x % p for x in range(1, p)}
def entry(i, j):
    return -1 if i == j or (j-i) % p not in qrs else 1
C = [j for j in range(p) if entry(0,j) == -1]
W = [[entry(i,j) for j in C] for i in range(1,p)]
assert all(sum(w) == 0 for w in W)
assert all(sum(w[j] for w in W) == 0 for j in range(10))
assert all(sum(w[j]*w[k] for w in W) == (18 if j == k else -2)
           for j in range(10) for k in range(10))
dot = lambda u,v: sum(a*b for a,b in zip(u,v))
pairs = [(u,v) for i,u in enumerate(W) for v in W[:i]]
assert Counter(dot(u,v) for u,v in pairs) == {2:63, -2:81, -6:9}
edges = {next(j for j in range(10) if u[j]==v[j]==1):
         next(j for j in range(10) if u[j]==v[j]==-1)
         for u,v in pairs if dot(u,v)==-6}
r = next(iter(edges))
for k in range(1,10):
    r = edges[r]
    assert (r == next(iter(edges))) == (k == 9)
assert sorted(sum(dot(u,v)==2 and u[j]!=v[j] for u,v in pairs)
              for j in range(10)) == [25]*9+[27]
```

The unit at five flags is not an absolute cutoff. There is a real change of geometry: the Petersen observer is on *rows*, while at nine flags the intrinsic new nine-clock is on *columns*, extracted from the most separated non-antipodal pairs.
