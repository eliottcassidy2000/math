# Ten-site planar cubic crossings force ratio two, even with arbitrary real weights

2026-12-22. The dyadic-only exact frontier computation [previous result](https://github.com/eliottcassidy2000/math/blob/547d12f06a654efafadec8cdbc38f7bf00710cb2/research/weil-planar-cubic-ratio-two-exact-ten-frontier-word-proof.md) extends to a sharp parameter rigidity theorem. **No unequal-weight planar subcubic acyclic crossover has at most eight interior vertices; a ten-vertex one exists for unequal weights if and only if their ratio is 2 or 1/2.** Internal weights may be arbitrary strictly positive reals. In particular the 2:1 minimum is exactly ten *even outside the dyadic model*, and every different unequal ratio needs at least twelve interior sites. We require the three named terminal lifts (heavy-only, light-only, both); no uniqueness assumption is needed. The known ten-vertex pure-dyadic construction at ratio two establishes sufficiency, and boundary conservation forces separate named bits whenever the weights differ.

## Complete symbolic grammar

Use the embedding-preserving upward-drawing reduction from the previous note (Di Battista and Tamassia, [Algorithms for plane representations of acyclic digraphs](https://doi.org/10.1016/0304-3975(88)90123-5)): retain the union of three chosen positive lifts, suppress degree-two sites, join consecutive inputs to an exterior source and consecutive outputs to an exterior sink. An ordered frontier changes by one adjacent split or merge per cubic vertex. Each frontier strand has a positive weight and a nonempty subset of the three selected-state bits. A split is exactly one of:

1. same mask on both children, weights x and w-x with 0<x<w;
2. disjoint nonempty masks with union equal to the original mask, both child weights w.

Merges are inverse. To obtain a *necessary* test we forget positivity and let each type-1 split introduce a new independent real variable x. Type-2 merges impose equality of weights. These are all affine forms in the variables and the boundary ratio R. Thus every rewrite skeleton has a finite linear system. If its equations already force a particular R, adding positivity cannot widen that ratio set.

Normalize V=1; start ((R,5),(1,6)) and target the reverse. Enumerate four steps from both ends (then five). Both searches are reversible as symbolic *relations*: when a merge is reversed a fresh variable for one child handles every possible split. At a common middle mask word equate the weights of corresponding strands. There are 4,420 half-skeletons each at depth 4, 4,156 matching-mask pairs; every pair's exact elimination forces R=1. At depth 5 there are 53,972 half-skeletons each. Of 185,874 joined skeleton pairs the projection to the R-coordinate is

| ratio condition | skeleton pairs |
|---|---:|
| R=1 | 184,578 |
| R=2 | 166 |
| R=1/2 | 166 |
| inconsistent | 964 |
| unrestricted | 0 |

These are counts of syntactic pairs, not distinct embeddings and not counts of positive solutions. The result excludes every other positive ratio without solving any inequality or discretizing internal weights. A shorter even-length rewrite can be padded by a split followed by its merge. Every reduced cubic graph has an even number of internal sites by handshaking. Thus the depth-four and depth-five exclusions bound *all* graphs with <=8 and <=10 interior vertices, respectively.

## Integer exact replay

```python
from collections import defaultdict, Counter
from math import gcd

def census(d):
    R = 2*d+1
    D = R+1
    def basis(c,j=0):
        a=[0]*D; a[0]=c
        if j: a[j]=1
        return tuple(a)
    def sub(a,b): return tuple(x-y for x,y in zip(a,b))
    def add(a,b): return tuple(x+y for x,y in zip(a,b))
    # strand = (mask, affine coefficient vector)
    s=((5,basis(0,R)),(6,basis(1))); t=s[::-1]

    def step(state,base):
        a,e,k=state
        for i,(m,w) in enumerate(a):
            v=basis(0,base+k)
            yield (a[:i]+((m,v),(m,sub(w,v)))+a[i+1:],e,k+1)
            for b in range(1,8):
                if b != m and b&m == b:
                    yield (a[:i]+((b,w),(m^b,w))+a[i+1:],e,k)
            if i+1<len(a):
                n,x=a[i+1]
                if m==n:
                    yield (a[:i]+((m,add(w,x)),)+a[i+2:],e,k)
                if not m&n:
                    yield (a[:i]+((m|n,w),)+a[i+2:],e+(sub(w,x),),k)
    def layer(root,base):
        q=[(root,(),0)]
        for _ in range(d):
            q=[r for st in q for r in step(st,base)]
        return q
    def normalize(a):
        g=0
        for x in a: g=gcd(g,x)
        return tuple(x//g for x in a) if g else a
    def project(E):
        E=list(map(normalize,E))
        for j in range(1,R):
            i=next((i for i,p in enumerate(E) if p[j]),None)
            if i is None: continue
            p=E.pop(i); q=p[j]
            E=[normalize(tuple(q*x-a[j]*y for x,y in zip(a,p))) if a[j] else a for a in E]
        val=None
        for a in E:
            if not a[R]:
                if a[0]: return 'inconsistent'
                continue
            g=gcd(a[0],a[R]); x=-a[0]//g; y=a[R]//g
            if y<0: x,y=-x,-y
            z=(x,y)
            if val is not None and z!=val: return 'inconsistent'
            val=z
        return val if val is not None else 'all'
    A=layer(s,1); B=layer(t,d+1)
    group=defaultdict(list)
    for b,e,k in B: group[tuple(m for m,w in b)].append((b,e))
    out=Counter()
    for a,e,k in A:
        for b,f in group[tuple(m for m,w in a)]:
            E=e+f+tuple(sub(x[1],y[1]) for x,y in zip(a,b))
            out[project(E)]+=1
    return len(A),len(B),out

assert census(4)==(4420,4420,Counter({(1,1):4156}))
assert census(5)==(53972,53972,Counter({(1,1):184578,'inconsistent':964,(2,1):166,(1,2):166}))
```

## Three historical mechanisms

- [August THM-3012 Thomae-orbit contiguity](https://github.com/eliottcassidy2000/math/commit/4befda4fcd17bf49d1745313c989f59693591e53): carry the entire affine parameter symbolically through all candidate rewrites, then solve linear equalities; a special ratio is detected exactly rather than sampled. Here the ratio set is finite despite a continuous menu of internal weights.
- [July THM-2922 shell/Macaulay distinction](https://github.com/eliottcassidy2000/math/commit/7a156cb8de9b4a57266933fb951712391dc87577): check whether equations or the box constraints are the real obstruction. Here equations already exclude every unequal ratio through eight; unlike that unrestricted shell, the linear system is not full in the boundary parameter.
- [Reciprocal Satake endpoint elimination](https://github.com/eliottcassidy2000/abstract-structures/commit/23b0c15bdc95d152ff7d05e8bdaf3cefac3f3c62): eliminate the hidden coefficient against two matched endpoint conditions. Here the two half-skeletons are matched strandwise and all route parameters are eliminated to expose the single exterior ratio, including its reciprocal symmetry.

The mathematical link to #151 is the difference between varying an auxiliary repair price and changing a physical collar's allowed simultaneous states. A finite set of physical rewrite skeletons may have exact continuous parameter exclusions. This result concerns the weighted-balance geometry and is not a proof of the general clique-selector conjecture, the original tournament J realization, or Ramanujan.
