# Sharp bounded-gap thresholds for common-residue Gilbreath wheel tapes

This extends the [least cap for a fixed residue word](https://github.com/eliottcassidy2000/math/blob/b83ef062c665de98d4978ceaa17d8d7ec87e00d4/research/gilbreath-minimal-gap-cap-and-first-square-precision-witt-pentagons.md) and the [unit-difference wheel language](https://github.com/eliottcassidy2000/math/blob/9a5902e29f44bf44a6848cf8a63994138be37d3f/research/gilbreath-unit-half-gap-differences-wheel-15-first-exclusions.md). Here the signs and the residue word may both vary. We fix a cap B on positive half-gaps, require each candidate point to be coprime to an odd wheel W divisible by 3, and fix c=|g_(i+1)−g_i| modulo 3. Everything concerns integer tapes passing the named wheel; no prime existence or Cramér-scale result follows.

For each entry in the right columns the first number is the least cap permitting indefinitely long tapes. The parenthesis gives the exact maximum number of vertices at *one below* that cap.

| Wheel W | c=0 | c=1 | c=2 |
|---:|---:|---:|---:|
| 3 | 3 (2) | 2 (2) | 4 (4) |
| 15 | 6 (4) | 4 (8) | 7 (8) |
| 105 | 9 (20) | 5 (14) | 8 (26) |
| 1155 | 12 (90) | 10 (200) | 10 (80) |
| 15015 | 15 (582) | 11 (1460) | 13 (1797) |

For example no wheel-15015 tape in branch 1 with every half-gap at most 10 can have more than 1460 vertices, but increasing the cap to 11 permits a cycle. A block of actual consecutive primes above 13 in that branch with those gap bounds necessarily passes that wheel, so the same necessary upper bound holds for it. This does not constrain the unrestricted branch.

## Why this checks every residue word at once

Use the state (x,g), the current point modulo W and the last half-gap. An edge to (x+2h,h) requires 1≤h≤B, a coprime new x, and |g−h|≡c mod 3. The initial state must also have x−2g coprime to W. Every actual gap tape gives a path; every path with a legal initial state gives an increasing integer tape from a sufficiently large odd representative. Thus unbounded length is equivalent to a cycle. Even if the previous gap inside an initial state would not have been legal, such a state cannot occur on a cycle, because then it has an incoming edge.

Remove sinks repeatedly. A nonempty leftover is equivalent to a cycle; in an acyclic case, starting from sinks gives the longest path. Add two vertices for the legal first recorded gap. The following replay checks every cap in the displayed range implicitly by monotonicity: absence at B−1 and existence at B certify the first one.

```python
from math import gcd
from collections import deque
def longest(W,B,c):
    A=[x for x in range(W) if gcd(x,W)==1]
    ix={x:i for i,x in enumerate(A)}
    opts=[[h for h in range(1,B+1) if abs(h-g)%3==c]
          for g in range(1,B+1)]
    deg=[sum((x+2*h)%W in ix for h in opts[g])
         for x in A for g in range(B)]
    L=[0]*len(deg)
    Q=deque(j for j,d in enumerate(deg) if d==0)
    count=0
    best=1
    while Q:
        j=Q.popleft()
        count+=1
        i,g=divmod(j,B)
        h=g+1
        x=(A[i]-2*h)%W
        if x not in ix: continue
        best=max(best,L[j]+2)
        for b in opts[g]:
            a=ix[x]*B+b-1
            L[a]=max(L[a],L[j]+1)
            deg[a]-=1
            if deg[a]==0: Q.append(a)
    return best if count==len(deg) else None
for W,caps,bounds in [
    (3,(3,2,4),(2,2,4)), (15,(6,4,7),(4,8,8)),
    (105,(9,5,8),(20,14,26)), (1155,(12,10,10),(90,200,80)),
    (15015,(15,11,13),(582,1460,1797))]:
    for c,(B,L) in enumerate(zip(caps,bounds)):
        assert longest(W,B,c) is None
        assert longest(W,B-1,c)==L
```

## A closed form for branch zero and a universal necessary fence

Let J(V) denote the largest cyclic gap between consecutive reduced residues modulo V, with J(1)=1. For any odd squarefree W=3V the exact zero-branch threshold is **3J(V)**. In a tape with at least three vertices the adjacent gaps have the same residue mod 3, and a nonzero common gap residue would hit 0 among three successive point residues. Thus every gap is a multiple of 3 and the residue of all points modulo 3 is fixed. Divide the half-gaps by 3. By CRT the allowable positions in this scaled coordinate are just a translate of the reduced residues modulo V: the affine map uses the invertible multiplier 6 modulo V. The cap must cross the largest reduced-residue gap to run indefinitely, and taking all the reduced residues attains it. More generally below this cap the maximal tape is exactly a longest cyclic run of reduced residues connected by jumps at most floor(B/3), with a two-vertex exception allowed for a tape having just one original gap. This recovers the c=0 automaton column without any sign search.

In all three branches B≥J(W) is necessary for infinite avoidance of the wheel, since in half-step coordinates the allowed positions form a translate of the reduced residues. Every bounded-gap walk must eventually cross every cyclic gap. As the wheel includes more primes, no fixed B can support arbitrarily long tapes against all these wheels: J(W) is at least the average gap W/φ(W), which diverges along the primorial wheels. This is compatible with the [admissible alternating construction](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md), whose gap cap is allowed to grow with requested length. It also does not supply a useful variable-cap estimate at the Cramér scale.
