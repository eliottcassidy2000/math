# The full outer chord: a first triangle, a first pentagon-only odd return, and a sharp eventual threshold

Take the diagram's rectangle with sides x,y and circumradial diagonal b=R; the new chord joins (R,0) to (0,R), so d=√2 R. Use *this full chord*, not the segment to the rounded diagonal lattice point in the [earlier octant cap](https://github.com/eliottcassidy2000/math/blob/127db08eebb8f35ea43b02ed39850b813028b037/research/first-25-chord-cap-square-sum-signed-collatz-density.md). In the strict octant retain positive unordered pairs x<y with x+y≥R and x²+y²≤R². Make each pair with x+y a square an edge of H_R. The sorted endpoint pair is an edge, not a graph vertex.

## The unmarked staircase count

Let N(R) count all lattice points in the disk, and D=floor(R/√2)−ceil(R/2)+1 count the diagonal points above the chord. The full nonnegative quadrant has (N(R)+4R+3)/4 points; exactly R(R+1)/2 nonnegative pairs lie strictly below the chord, and all are inside the disk. Subtract these and D, halve by reflection, and delete the axis point (0,R). The strictly positive, strict-octant staircase has
`L(R)=(N(R)+3−2R²+2R−4D−8)/8`.
Thus after removal of the explicit chord, axis and diagonal terms its discrepancy is exactly one eighth of N(R)−πR². This is a literal reformulation of the Gauss discrepancy, not an improved estimate.

## The odd-return result

The first nonbipartite H_R is at R=121, with triangle 48,73,96 (square roots 11,12,13). The first nonbipartite H_R **without a triangle** is R=144. Its odd girth is five:
`45 → 124 → 72 → 97 → 99 → 45`
with square labels `169,196,169,196,144`. The first four reflections x↦label−x compose to the translation x↦x+54, and the chord reflection x↦144−x closes the word with return x↦90−x. In the [older square-label palette](https://github.com/eliottcassidy2000/math/blob/1ec19e6d4f947d2d6c94913dbd3f5e551d04bdb8/research/first-25-square-sum-cycle-palette-and-five-edge-repair.md), only the 144 label remains modulo 2.

Sharp eventual statements: every integer R≥234 has an odd cycle, and every integer R≥444 has a triangle (R=233 is bipartite and R=443 is triangle-free but not bipartite). The finite test below handles R through 443; the infinite tail is analytic. Triangle radii for the consecutive roots k,k+1,k+2 with odd k≥23 comprise the whole integer interval
`[ceil(sqrt(y²+z²)), k²]`,
where x=(k²−2k−3)/2, y=(k²+2k+3)/2, z=(k²+6k+5)/2. At k=23 the left end is 444. The next interval begins no later than k²+1, because
`4(k²+1)²−(k²+6k+11)²−(k²+10k+21)² = 2k⁴−32k³−192k²−552k−558`
is positive for k≥23 (expand in k−23). This bound on each next interval also proves that it is nonempty.

The pentagon likewise extends to a literal square-rung family. For even k≥12 put C=k², A=(k+1)², B=(k+2)², h=B−A, u=C/2−h. The vertices are u,A−u,u+h,A−u−h,u+2h, with square labels A,B,A,B,C. They are positive and distinct, and the maximum squared norm occurs at the adjacent pair A−u, u+h. At R=C its margin is k⁴/2−4k³−20k²−32k−16, positive by expansion in k−12. The smaller even k fail positivity or the norm test. This is a five-letter reflection relation with a closure condition, not the [Mac Lane/Farey half-turn](https://github.com/eliottcassidy2000/abstract-structures/blob/85c17be7a459c624df1049c45abbb9a70e4c99c0/abstract-concepts/farey-markov-half-turn-tetrahedra-four-is-sharp.md) relation.

## Marked width-two and Collatz comparisons

The chord port 45:99 has reduced odds 5:11. They occur exactly as the two minimal-element choices in an eight-element width-two poset: chains A1<...<A5, B1<B2<B3, with the added condition B2<A2. If A1 comes before B2 there are two placements for A1 and five remaining interleavings each; if A1 comes after B2 there are six. This gives 16 extensions; exactly 5 start with A1 and 11 with B1. Append, by ordinal sum, the five-element poset on two chains of lengths 2 and 3 with the first element of the short chain below the last of the long one. It excludes one of ten shuffles. The marked counts become **144=45+99** on 13 elements. This is an explicit example of the [Chan–Pak marked deletion/continued-fraction mechanism](https://arxiv.org/abs/2401.09723), not a new bound on the general prescribed-extension conjecture.

Appending the unconstrained 2-chain and 3-chain shuffle factor multiplies the same marked count by ten, **1440=450+990**. But geometric scaling by ten does *not* preserve the square-labelled pentagon: all scaled labels are nonsquares, and in fact no square-sum edge can lie on the line x+y=1440. Geometric dilation of a square-labelled edge preserves the square condition exactly when its positive integer scale is itself square. Meanwhile H_1440 has 22 triangles: for example 642,802,879 has roots 38,39,41. None of the five edges in the 144 witness is a single signed odd-to-odd Collatz step (each touches an even vertex or fails 2^a·y=3x±1 in both orders). This is why keeping the chord port, affine return, and Collatz-step marks separate is necessary.

## Exact finite replay (Python)

```python
from itertools import combinations
from math import isqrt

def sums(R):
    # R <= k² <= sqrt(2) R, no floating point
    return [k*k for k in range(isqrt(R-1)+1,isqrt(isqrt(2*R*R))+1)]

def G(R):
    g = [set() for _ in range(R+1)]
    for s in sums(R):
        for x in range(max(1,s-R),(s+1)//2):
            y=s-x
            if x*x+y*y<=R*R:
                g[x].add(y); g[y].add(x)
    return g

def bipartite(g):
    color={}
    for a in range(1,len(g)):
        if a in color: continue
        color[a]=0
        q=[a]
        for x in q:
            for y in g[x]:
                if y not in color: color[y]=1-color[x]; q.append(y)
                elif color[y]==color[x]: return False
    return True

def triangles(R):
    out=[]
    for a,b,c in combinations(sums(R),3):
        if (a+b+c)%2: continue
        x,y,z=(a+b-c)//2,(a+c-b)//2,(b+c-a)//2
        if x>0 and y*y+z*z<=R*R: out.append((x,y,z))
    return out

B={R:bipartite(G(R)) for R in range(1,444)}
T={R:triangles(R) for R in range(1,444)}
assert min(R for R in B if not B[R])==121
assert min(R for R in B if not B[R] and not T[R])==144
assert max(R for R in B if B[R])==233
assert max(R for R in T if not T[R])==443
assert len(triangles(1440))==22
p=[45,124,72,97,99,45]
assert all(y in G(144)[x] for x,y in zip(p,p[1:]))
```
