# Range two handles two lies on the 31 certified Gauss disks

For every distinct lattice disk of real radius 1 through 7, and for integer radii 8 through 15, the exact no-erasure budget with one final adaptive pair read is **2c+1** for two lies, where c counts the lattice sites and ground. All non-ground pairs have Manhattan distance at most two. These are the same 31 shapes as the [odd cubic layer](https://github.com/eliottcassidy2000/math/commit/2e211172668d2d35323d40cfe7b5a1d924a04d4a), but taking two copies of that layer would spend too many reads, while doubling a Hamilton cycle leaves tight three-part cuts. A disjoint perfect matching and its contracted certificate suffice.

## Matching quotient lemma

Let H be a simple cubic 3-edge-connected graph, and let M be a perfect matching disjoint from H. Contract every matched pair in H to obtain the degree-six multigraph H/M; parallel edges retain their multiplicities. If H/M is 6-edge-connected, then the four-regular simple graph G=H+M has every ordinary cut at least four and every three-part partition at least seven crossing edges.

For ordinary cuts, G has at least three crossings from H and every G-cut is even. If a three-part partition had at most six crossings, all its shores would have boundary exactly four in G. The total crossing count from H in that partition is at least five (sum three H-boundaries of at least three, then divide by two and round up). Thus at most one matching edge crosses. Some shore is untouched by any crossing matching edge, so it is a union of whole matched pairs. Its H-boundary would be four, contradicting the quotient's minimum six. Notice that the argument only needs one intact shore of a candidate tight partition; it does not require every non-singleton 4-cut of G to disappear.

## Application and exact certificates

For each shape combine [Euclid's original cubic edge file](https://github.com/eliottcassidy2000/math/blob/171ff555b4499b349bbe15624a18eef53b1e9231/05-knowledge/results/euclid_gauss_disk_range_two_cubic_certificates_20261211.jsonl) with the [companion literal matching file](riemann_gauss_disk_range_two_matching_certificates_20261211.jsonl). Each line is [squared radius, pairs]. Lattice points are numbered in lexicographic order with ground last. The matching is disjoint from H, spans all vertices, and uses only physical contacts. Each contracted graph has minimum cut exactly six. The largest disk has c=710 and contracts to 355 vertices.

The [one-final-pair theorem](https://github.com/eliottcassidy2000/math/commit/ee6cd5ece3376b34401e130cbc1dc9ac7ce39576) requires minimum two-part and three-part crossing weights 4 and 7 for t=2, so the construction uses exactly 2c fixed reports and at most one final read. The singleton cuts force at least 2c reports in any workable prefix; a fixed-only bank needs cut distance five, hence more than 2c reports. Thus the worst-case optimum is 2c+1. Adding t-2 copies of the physical Hamilton cycle gives the corresponding optimum tc+1 for t>=2 on the same shapes, because a Hamilton cycle crosses each boundary at least twice. No all-radius matching construction is claimed.

The file was found by sampling perfect matchings in the unused range-two graph, but verification only uses the literal edges. An independent verifier is below; BFS augmentations check root-to-target connectivity in 5,127 original and 2,548 contracted pairs. For undirected unit edges the signed flow on one edge lies between -1 and 1, which is why both orientations share the same edge index.

```python
import json, sys
from collections import deque
from math import isqrt

def read(path):
    return dict(map(json.loads, open(path)))

def checked_flow(n, E, k):
    adj=[[] for _ in range(n)]
    for e,(v,w) in enumerate(E):
        assert v!=w
        adj[v].append((w,e,1)); adj[w].append((v,e,-1))
    for sink in range(1,n):
        F=[0]*len(E)
        for step in range(k):
            seen={0:None}; q=deque([0])
            while q and sink not in seen:
                v=q.popleft()
                for w,e,d in adj[v]:
                    if w not in seen and F[e]*d<1:
                        seen[w]=(v,e,d); q.append(w)
            assert sink in seen
            w=sink
            while w:
                v,e,d=seen[w]; F[e]+=d; w=v

cub, mat=map(read,sys.argv[1:3])
expected={x*x+y*y for x in range(8) for y in range(8) if 1<=x*x+y*y<=49}
expected.update(k*k for k in range(8,16))
assert cub.keys()==mat.keys()==expected
for R,H in cub.items():
    B=isqrt(R)
    P=[(x,y) for x in range(-B,B+1) for y in range(-B,B+1) if x*x+y*y<=R]
    n=len(P)+1; ground=n-1
    M=mat[R]; seen=set(); deg=[0]*n; label=[-1]*n
    for j,bank in enumerate([H,M]):
        for e,(u,v) in enumerate(bank):
            assert 0<=u<n and 0<=v<n and u!=v
            uv=tuple(sorted((u,v))); assert uv not in seen; seen.add(uv)
            if u!=ground and v!=ground:
                assert sum(abs(a-b) for a,b in zip(P[u],P[v]))<=2
            if j==0:
                deg[u]+=1; deg[v]+=1
            else:
                assert label[u]==label[v]==-1
                label[u]=label[v]=e
    assert all(d==3 for d in deg)
    assert all(l>=0 for l in label)
    checked_flow(n,H,3)
    checked_flow(len(M),[(label[u],label[v]) for u,v in H],6)
print("verified",len(cub),"physical graphs and matching quotients")
```
