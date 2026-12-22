# Three ternary columns suffice for the six-row construction

The [ternary buffer construction](https://github.com/eliottcassidy2000/math/blob/1d9c3c8550858762be2f7bb1682fa645f4ff9820/research/hadamard-gilbreath-six-word-ternary-buffer.md) has a uniform buffer of 27 ternary columns. In fact, for every B≥1 and C≥3, six rows with a binary–ternary anchor attain the agreement cap ceil((2B+C)/5). They tile the mixed address space. Thus the same pair-count bound is sufficient throughout this larger range. This does not classify C=1,2 for all B, or minimize the required buffer.

Use its ten-binary block (four agreements per pair) and five-ternary block (one agreement per pair). Reduce B modulo ten, and reduce C modulo five into the interval [3,7]. The following 45 small checks handle residual B=1,...,9; they enforce the existence of an actual anchor pair, not merely the pair-agreement budget. At residual B=0 take part or all of repeated ternary one-factorizations and append the required binary blocks. Relabel the ternary factorization before appending so its first matching crosses a named binary split. Adding complete blocks increases the cap exactly by the agreements they add, and preserves the anchor.

```python
from itertools import combinations
V=tuple(range(6))
E=list(combinations(V,2))
P=[sum(1<<j for j,(x,y) in enumerate(E) if (x in T)==(y in T))
   for T in combinations(V,3) if 0 in T]
def match(S):
    if not S:
        yield 0; return
    x,*W=S
    for y in W:
        for m in match(tuple(z for z in W if z!=y)):
            yield m|(1<<E.index((x,y)))
Q=list(match(V))
assert len(P)==10 and len(Q)==15
for b in range(1,10):
    for c in range(3,8):
        d=(2*b+c+4)//5
        left=[d]*15
        S=[]
        def visit(i,start):
            if i==b+c:
                return any(not (p&q) for p in S[:b] for q in S[b:])
            A=P if i<b else Q
            for j in range(start,len(A)):
                a=A[j]
                I=[k for k in range(15) if a>>k&1]
                if any(not left[k] for k in I): continue
                for k in I:left[k]-=1
                S.append(a)
                if visit(i+1,0 if i+1==b else j):return True
                S.pop()
                for k in I:left[k]+=1
            return False
        assert visit(0,0), (b,c)
```

The balanced binary columns are split into two triples; a balanced ternary column is a perfect matching on the six rows (its three pairs receive the three trits). Their agreement masks being disjoint means the matching crosses the split, so the two columns name all six rows bijectively. This makes the row set a graph over its two anchor coordinates: translating by all non-anchor digit offsets tiles the full sector. In particular the exclusive band excluding seven rows, 9B+5C>21d, now uses the exact six-row tile for all B≥1,C≥3 when 2B+C≤5d. This is a finite readout construction, not a primality result.
