# Range two supports the odd cubic layer on 31 Gauss disks

This is a **finite, exact** follow-up to [the all-radii even-distance construction](euclid_gauss_disk_range_two_even_cut_optimum_20261211.md) and [Nemenyi's all-distance range-four guarantee](nemenyi_gauss_disks_range_four_odd_cut_and_final_pair_20261211.md). On every distinct lattice disk for real radii 1≤R≤7, and at each integer radius 8 through 15, there is a simple spanning cubic, 3-edge-connected contact graph of Manhattan reach two. It includes one ground vertex for singleton reads. This does not address ungrounded odd-order disks or claim all radii.

For each of these 31 disks write c=N+1 for the number of vertices including ground.

- **Fixed bank:** For any odd D≥3, take the cubic layer plus (D−3)/2 copies of the range-two Hamilton cycle. The minimum cut is D, and the number of reads is exactly Dc/2. Even D already follows at all radii from the Hamilton cycle.
- **One final pair with flagged erasures:** For t,s≥1 put K=2t+s. Use the appropriate fixed threshold-K bank as the prefix. The exact total is Kc/2+1, with the last read also erasable. In this certified range, this includes both parities of s.
- **One final pair with no erasures:** For t≥3 take two copies of the cubic layer and t−3 copies of the cycle. A nontrivial two-part cut costs at least 2t. Each cubic layer contributes at least ceil(3·3/2)=5 across any three-part cut, so the three-part cost is at least 10+3(t−3)=3t+1. The [group-valued cut criterion](https://github.com/eliottcassidy2000/math/commit/ee6cd5ece3376b34401e130cbc1dc9ac7ce39576) gives tc+1 exact reads. The t=2 case at reach two is not implied by this construction.

Optimality in each case follows by summing the singleton-cut degree bounds. If an optimal prefix already uses that many reads and the maximum budget is the same, there are no final reads on any transcript, and a fully fixed scheme needs one more unit of cut distance.

## Certificate

[Literal edges, sorted by squared radius](https://github.com/eliottcassidy2000/math/blob/171ff555b4499b349bbe15624a18eef53b1e9231/05-knowledge/results/euclid_gauss_disk_range_two_cubic_certificates_20261211.jsonl). Coordinates are sorted lexicographically, then ground has the last index. Positive integer squared radii with no lattice points on the boundary need no extra entry: the graph is unchanged.

The search used a binary degree-three feasibility model and rejected cuts of size below three. The independent checker below uses **no optimization software**. It verifies every physical contact, checks all degrees, and exhibits three edge-disjoint routes from ground to each site via integral unit-capacity augmentations. Therefore every cut has size at least three.

```python
import sys,json
from collections import deque
from math import isqrt
from pathlib import Path

seen=set()
for line in Path(sys.argv[1]).read_text().splitlines():
    rs,E=json.loads(line)
    assert rs not in seen
    seen.add(rs)
    b=isqrt(rs)
    P=[(x,y) for x in range(-b,b+1) for y in range(-b,b+1) if x*x+y*y<=rs]
    ground=len(P)
    n=ground+1
    A=[[] for _ in range(n)]
    U=set()
    for i,(u,v) in enumerate(E):
        assert 0<=u<n and 0<=v<n and u!=v
        assert tuple(sorted((u,v))) not in U
        U.add(tuple(sorted((u,v))))
        if u!=ground and v!=ground:
            x,y=P[u]; a,b=P[v]
            assert abs(x-a)+abs(y-b)<=2
        A[u].append((v,i,1))
        A[v].append((u,i,-1))
    assert all(len(row)==3 for row in A)
    for target in range(ground):
        flow=[0]*len(E)
        for _ in range(3):
            parent=[None]*n
            parent[ground]=(ground,-1,0)
            q=deque([ground])
            while q and parent[target] is None:
                u=q.popleft()
                for v,i,d in A[u]:
                    if parent[v] is None and flow[i]*d<1:
                        parent[v]=(u,i,d)
                        q.append(v)
            assert parent[target] is not None,(rs,target)
            v=target
            while v!=ground:
                u,i,d=parent[v]
                flow[i]+=d
                v=u
expect={k*k for k in range(1,16)}|{x*x+y*y for x in range(8) for y in range(8) if 1<=x*x+y*y<=49}
assert seen==expect,sorted(expect-seen)
print("certified shapes:", len(seen))

```

## A construction move for the all-radii question

Subdivide two distinct edges of a cubic 3-edge-connected graph and join the two new subdivision vertices. The graph remains cubic and 3-edge-connected: a cut that splits old vertices still crosses at least as many edges, since each old edge becomes a path with private internal vertices. A cut with only new vertices on one shore has size three or four. This move can therefore insert nearby pairs of boundary sites without needing a fresh global min-cut search, whenever all five affected contacts fit range two. Several shells expose new sites far apart, so the lemma alone does not induct across all radii.
