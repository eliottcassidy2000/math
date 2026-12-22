# Exactly 64 checksum symbols for two wrong phases and one erasure

This continues the [11-symbol one-error result](https://github.com/eliottcassidy2000/math/blob/8f2de53f958504504c59ae3565e3ec2d1c622750/research/gilbreath-1440-wrong-phase-trusted-11-symbol-checksum.md) on the same fixed cap-43 witness. Read the six named phases once; the separately stored checksum is trusted.

For each pair of words let d be the minimum Hamming distance of their successful six-coordinate tapes. Correcting two arbitrary phase errors requires distinct checksum symbols when d≤4, because radius-two balls intersect exactly in that case. Thus a shared checksum class must be a clique in the graph d≥5. The exact replay below shows this graph has 1,912 edges and 1,152 triangles but no four-clique. This would force at least 43 symbols; it does not by itself prove 64 for two errors.

For **two errors plus one announced erasure**, the conflict threshold is instead d≤5. The graph of permitted pairs d=6 is triangle-free (it is bipartite by switch bit 6) and has 384 edges. Therefore each checksum class has size at most two. A perfect matching is particularly simple: for every w, each of w XOR 95, w XOR 125, and w XOR 127 differs in all six phases from w, for every choice of the two successful vectors. Pair by any one of these offsets to get an exact minimum of 64 symbols. The same applies to one error plus three erasures, or five erasures. Three errors require all 128 symbols, since the six-coordinate distance can never exceed six.

## Replay

Construct the successful tapes using the linked eleven-symbol certificate or its linked construction. Let M[w] list all successful six-coordinate tapes for w. Then:
```python
from itertools import combinations
N=128
def d(u,v):
    return min(sum(a!=b for a,b in zip(q,r)) for q in M[u] for r in M[v])
D=[[d(u,v) for v in range(N)] for u in range(N)]
G=[{v for v in range(N) if D[u][v]>=5} for u in range(N)]
assert sum(map(len,G))==3824
T=[(u,v,w) for u in range(N) for v in G[u] if u<v
   for w in G[u]&G[v] if v<w]
assert len(T)==1152
assert all(not(G[u]&G[v]&G[w]) for u,v,w in T)
H=[{v for v in range(N) if D[u][v]==6} for u in range(N)]
assert sum(map(len,H))==768
assert all((u^v)&64 for u in range(N) for v in H[u])
assert [b for b in range(1,N) if all((u^b) in H[u] for u in range(N))]==[95,125,127]
```

The budget-5 result is exact, and the budget-4 alphabet remains bounded below by 43 and above by 64. All statements concern decoding this particular witness, not simultaneous primality or the leading Gilbreath wall.
