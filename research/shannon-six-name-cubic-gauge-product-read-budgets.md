# The six-name cubic gauge code is a direct product with two different physical weights

Use [Lagrange's full six-name classification](lagrange-ten-slab-six-name-cubic-gauge-classification.md). The support is named, and normalize the sign by the positive excluded pole. A cubic gauge is exactly a pair (G,H), G a 2-factor of K6 (70 choices), H a pentagon of K5 (12 choices). The 840 states have a direct-product reading geometry. This note does not classify larger essential supports.

On complementary five-of-ten patterns there are 126 physical sites. For a six-name support:
- Weight five or one on the support: 6 projective sites, all gauge-independent.
- Weight four or two: 15 logical sites, one per pair of missing/present names, each has 4 physical copies (choose one unused coordinate).
- Weight three: 10 logical sites, one per complementary triple pair (mark a reference name), each has 6 physical copies (choose two unused coordinates).
Thus the full sign Hamming distance between two normalized gauges is exactly 4|E(G)△E(G')|+6|E(H)△E(H')|. Each nonzero factor distance is at least 4: equal-degree graphs cannot differ in one pair of edges; a nonempty balanced alternating circuit has at least four edges. Both factors attain 4 by a 2-switch. The minimum physical distance of the 840-gauge bank is therefore 16, and with all 126 sites one recovers despite 2e+s<=15 errors/erasures. Seven wrong reads plus one erasure are allowed, eight wrong reads are not.

## Optimal fixed sparse reads, known support and normalized pole

A fixed physical bank is a partition into independent G and H tests plus uninformative weight-five reads. For zero faults it must distinguish both factors; for a single erased read each factor must independently have distance 2. A repeated physical copy of a logical query cannot help distinguish it noiselessly.

For G the minimum noiseless number is 8 and the minimum distance-two number is 9, with respectively 90 and 10 subsets of distinct logical queries attaining them. For H these minima are 5 and 6 with 162 and 15 subsets. The no-fault minima also show repeated copies cannot improve the one-erasure minima: with fewer reads than 9 for G or 6 for H, all reads must be distinct just to separate the states. Thus the joint exact no-fault budget is 13, the one-erasure budget 15. The exact one-wrong-read budget is 14+9=23 even allowing repeated logical queries at distinct physical copies (proof below).

Finite replay (Python, elementary exhaustive subsets):
```python
from itertools import combinations
def atlas(n):
    E=list(combinations(range(n),2))
    C=[]
    for s in range(1<<len(E)):
        if s.bit_count()!=n: continue
        d=[0]*n
        for i,(a,b) in enumerate(E):
            if s>>i&1: d[a]+=1;d[b]+=1
        if d==[2]*n: C.append(s)
    dif={a^b for a,b in combinations(C,2)}
    out=[]
    for D in (1,2,3,4):
        good=[m for m in range(1<<len(E))
              if all((m&z).bit_count()>=D for z in dif)]
        k=min(m.bit_count() for m in good)
        out.append((k,sum(m.bit_count()==k for m in good)))
    return len(C),len(dif),out
assert atlas(6)==(70,495,[(8,90),(9,10),(14,15),(15,1)])
assert atlas(5)==(12,31,[(5,162),(6,15),(9,10),(10,1)])
```
For distance two the optimal G bank is a K3,3 between two triples, and the H bank is K2,3; the counts 10 and 15 arise from the 10 labeled bipartitions in each case and the five additional H banks K4 plus an isolate (the displayed code counts all). The result should not be confused with the twelve regular Petersen gauges on ten opposition pairs. It encodes 840 cubic states on the larger slab.

## Other archives

The product split is the exact independent-choice version of [Ferrers and cubic panel gluing](shannon-27-125-cubic-affine-panel-universal-smith-law.md). Multiplicity of physical copies is separate from code distance, as in [the noisy gauge bank](shannon-petersen-regular-gauge-twelve-simplex-frames-rook-read-budget.md). Different logical factors can have different physical weights, comparable to the [27/125 density law](shannon-27-125-central-cubic-three-five-density-contrast.md). None identifies a local sign code with an open arithmetic conjecture.

## Weighted-copy exclusion for one wrong report

If a logical query is read at t physical copies, its contribution to distance is t. Truncate t at 3 for the distance-three test. Every 4-cycle on K5 or K6 occurs as a symmetric difference of two appropriate graphs in its factor: the finite factor lists above verify all those cycles. Summing the four-cycle constraints gives L>=ceil(3*binom(n,2)/4), i.e. 12 or 8. The following branch-and-bound certifies no weighted bank of 12 or 13 reads for n=6, and none of 8 for n=5. By coordinate symmetry and a total below the number of edges, one can assume query 0 has multiplicity zero. At each recursion, a constraint is pruned only if its remaining possible contribution is too small. All 4-cycle tests suffice for this lower bound; the simple distinct bank omitting one edge attains distance 3 against all differences.

```python
from itertools import combinations
def possible(n,L):
    E=list(combinations(range(n),2))
    C=[]
    for s in range(1<<len(E)):
        if s.bit_count()!=n: continue
        d=[0]*n
        for i,(a,b) in enumerate(E):
            if s>>i&1:d[a]+=1;d[b]+=1
        if d==[2]*n:C.append(s)
    diff={a^b for a,b in combinations(C,2)}
    F=[[i for i in range(len(E)) if x>>i&1]
       for x in diff if x.bit_count()==4]
    assert len(F)==3*len(list(combinations(range(n),4)))
    inc=[[j for j,a in enumerate(F) if i in a] for i in range(len(E))]
    rem=[4]*len(F);s=[0]*len(F)
    def go(i,b):
        if i==len(E):return b==0 and min(s)>=3
        hi=min(3,b) if i else 0
        lo=max([0]+[3-s[j] for j in inc[i] if rem[j]==1])
        for w in range(lo,hi+1):
            for j in inc[i]:rem[j]-=1;s[j]+=w
            ok=all(s[j]+min(b-w,3*rem[j])>=3 for j in range(len(F)))
            ans=ok and go(i+1,b-w)
            for j in inc[i]:rem[j]+=1;s[j]-=w
            if ans:return True
        return False
    return go(0,L)
assert not possible(6,12)
assert not possible(6,13)
assert not possible(5,8)
```
