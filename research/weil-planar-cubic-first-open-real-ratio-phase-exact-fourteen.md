# The first open real-ratio crossover phase is exactly fourteen cubic vertices

2026-12-22. [The fourteen-site explicit open interval](https://github.com/eliottcassidy2000/math/blob/4d26f9accb3d5157a7f201f22f86677569b84e14/research/weil-planar-cubic-irrational-open-interval-fourteen-site-carrier.md) is optimal for open ratio phases over unrestricted positive real internal weights. **No planar subcubic acyclic crossover with <=12 interior vertices admits any irrational terminal ratio.** The finite set of rigid rational ratios at budget twelve is not classified here. Every ratio in (1,2) is attained at fourteen cubic vertices. In particular every irrational ratio in (1,2) has exact minimum 14, and there is no smaller open interval anywhere in the positive ratio axis.

## Why a subspace rather than a symbolic split history suffices

Use the complete ordered three-mask frontier grammar from [the embedding-preserving st-sweep argument](https://github.com/eliottcassidy2000/math/blob/547d12f06a654efafadec8cdbc38f7bf00710cb2/research/weil-planar-cubic-ratio-two-exact-ten-frontier-word-proof.md), but allow arbitrary real positive weights. A history's feasible weights satisfy homogeneous rational linear equations and strict positivity. Forget positivity for a necessary test. For any fixed ordered mask word m, retain the linear subspace over Q of all possible vectors (U,V,w_1,...,w_l), after eliminating all unobserved split parameters. The real solutions are exactly its real scalar extension. Every next move transforms this subspace by a linear image or an intersection with one equality, so canonical row-space deduplication loses no information for the relaxed test.

- Same-mask split: replace w by (0,w) and adjoin the vector (1,−1) on those positions, allowing arbitrary x,w−x.
- Disjoint-mask split: duplicate the weight coordinate, partition the mask.
- Same-mask merge: sum the coordinates.
- Disjoint-mask merge: intersect the space with their equality before retaining one coordinate.

Keep **only** subspaces whose projection onto (U,V) has rank two. A rank-one rational boundary projection specifies a rational ratio (or zero/infinity), and every subsequent move leaves U,V unchanged, so rank lost here cannot recover. A fixed topology which admits an irrational positive ratio has a rank-two rational projection: a rational one-dimensional subspace contains only rational slopes. Positivity is deliberately omitted, enlarging the rank-two search space and making a negative result stronger. The use of two independent boundary coordinates avoids both irrational algebra and a denominator cutoff.

The start masks are (5,6), initial basis rows (1,0,1,0),(0,1,0,1). The goal is the reversed word with the SAME U,V columns. Both endpoint search balls are images of each other under reversal of the strand coordinates only. Grow the rank-two subspace graph to radius six from the start, canonicalize after each move and deduplicate; the shell sizes are

    1, 6, 27, 118, 507, 2144, 9295

for 12,098 distinct states and 9,198 distinct mask words. Match a state with the strand reversal of one whose mask word reverses it. There are exactly 128 pairs. Intersect their weight subspaces and project to the two common boundary coordinates. **None of the 128 intersections has rank two.**

A <=12-site graph can be cut in half into two histories each of length <=6. For an irrational ratio every intermediate subspace from either endpoint has rank two, so that history would occur in the search and its meeting intersection would have rank two. Contradiction. The fourteen-site witness works for the whole interval including irrationals, proving exact threshold. The argument does not rule out twelve-site crossings at rational ratios because those histories were intentionally removed as soon as their boundary rank dropped.

## Exact executable replay (Python integer arithmetic)

```python
from collections import defaultdict
from math import gcd
def norm(a):
    a=tuple(a)
    g=0
    for v in a: g=gcd(g,v)
    a=tuple(v//g for v in a) if g else tuple(a)
    return tuple(-v for v in a) if next((v for v in a if v),0)<0 else a
def comb(a,u,b,v): return norm(u*x+v*y for x,y in zip(a,b))
def canon(A,n):
    A=[norm(a) for a in A if any(a)]
    k=0
    for j in range(n):
        p=next((i for i in range(k,len(A)) if A[i][j]),None)
        if p is None: continue
        A[k],A[p]=A[p],A[k]
        q=A[k]; d=q[j]
        for i in range(len(A)):
            if i!=k and A[i][j]: A[i]=comb(A[i],d,q,-A[i][j])
        k+=1
    return tuple(A[:k])
def rank2(B): return len(B)>=2 and B[0][0]!=0 and B[1][1]!=0
def moves(st):
    m,B=st; n=len(m)+2
    def make(mm,A):
        C=canon(A,len(mm)+2)
        if rank2(C): return mm,C
    for i,a in enumerate(m):
        j=i+2
        v=[0]*(n+1);v[j]=1;v[j+1]=-1
        yield make(m[:i]+(a,a)+m[i+1:],
          [w[:j]+(0,w[j])+w[j+1:] for w in B]+[v])
        for b in range(1,8):
            if b!=a and b&a==b:
                yield make(m[:i]+(b,a^b)+m[i+1:],
                    [w[:j]+(w[j],w[j])+w[j+1:] for w in B])
        if i+1<len(m):
            b=m[i+1]
            if a==b:
                yield make(m[:i]+(a,)+m[i+2:],
                    [w[:j]+(w[j]+w[j+1],)+w[j+2:] for w in B])
            if not a&b:
                p=next((i for i,w in enumerate(B) if w[j]!=w[j+1]),None)
                C=B
                if p is not None:
                    q=B[p];d=q[j]-q[j+1]
                    C=[comb(w,d,q,-(w[j]-w[j+1])) for i,w in enumerate(B) if i!=p]
                yield make(m[:i]+(a|b,)+m[i+2:],[w[:j]+(w[j],)+w[j+2:] for w in C])

start=((5,6),((1,0,1,0),(0,1,0,1)))
Q={start};seen=set(Q);sizes=[1]
for _ in range(6):
    Q={t for s in Q for t in moves(s) if t is not None and t not in seen}
    seen.update(Q);sizes.append(len(Q))
assert sizes==[1,6,27,118,507,2144,9295]
assert len(seen)==12098
groups=defaultdict(list)
for m,B in seen: groups[m].append(B)
assert len(groups)==9198

def common_rank(A,B):
    n=len(A[0])
    # First n entries of rows encode A minus reversed B. Last
    # two entries encode the boundary projection of A's vector.
    M=[a+a[:2] for a in A]+[tuple(-x for x in b[:2]+b[2:][::-1])+(0,0) for b in B]
    C=canon(M,n+2)
    return sum(not any(row[:n]) and any(row[n:]) for row in C)
tested=0
for m,A in seen:
    for B in groups.get(m[::-1],()):
        tested+=1
        assert common_rank(A,B)<2
assert tested==128
```

The hosted exact-integer replay used fraction-free integer elimination and produced the asserted shell counts and all 128 negative comparisons. Canonical rows had absolute coefficient at most 2; integer code above removes any numerical issue. The whole search uses no positivity, no weight grid, no topology restrictions beyond the already proved ordered sweep.

## Three archive splices

- [Rank-six dyadic Petersen charts via Klein projections](https://github.com/eliottcassidy2000/math/commit/0793d3e8a95b7c367cdd44ea45c7174134de6321): distinguish a rank stratum from a particular choice of coordinates, then count the entire class of projections. Here row-space equality prevents duplicate histories from inflating the search.
- [Fixed-head-rank projected Jordan filtration](https://github.com/eliottcassidy2000/math/commit/b4d6a376a02b24aea9f7b4c63a99f348805724fd): the rank of a chosen projection matters separately from total rank. Here boundary rank two is precisely the irreversible necessary register for irrational variation.
- [8192-row additive seam high-direction subspace](https://github.com/eliottcassidy2000/abstract-structures/commit/772ab634be0b737bec0f7dad6817902f881760db): closure and canonical subspace structure replace a raw direction list. Here each partial rewrite history is compressed to the exact linear relation visible at the frontier.

This closes the first continuous phase of the freely weighted balance relaxation but not the actual tournament J realizability nor Erdős #151.
