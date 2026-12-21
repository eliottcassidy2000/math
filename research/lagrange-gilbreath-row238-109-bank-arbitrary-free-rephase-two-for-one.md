# Rephasing all three free primes does not repair a two-for-one deletion from the 109-class bank

[Hardy's fixed-phase three-for-two barrier](https://github.com/eliottcassidy2000/math/blob/808bbb0243d9307f8c67cce4f523eac8e16cc6df/research/hardy-gilbreath-row238-109-bank-three-for-two-boundary.md) leaves a different question: what if all three small free primes can change simultaneously? For [Shannon's 109-class bank](https://github.com/eliottcassidy2000/math/blob/1436eeb8247a950a5bcb06fe78124cc1eb88cbeb/research/shannon-gilbreath-row238-109-prime-three-for-two.md), deleting one paid class or replacing two with one still leaves **at least six holes** before applying the four large singleton guards, even with arbitrary simultaneous phases at **61, 71, 809**. The minima are sharp in both searches. This does not settle three-for-two with rephasing, nor does it exclude 108 classes globally.

The key is to form the exposed set using only the surviving **paid** rows. Restore the three free rows and the replacement as four named, independent choices of residues, and maximize their actual union on that exposed set. The paid replacement may reuse a deleted prime at a different residue. It may be arbitrarily large: if it hits two even offsets it divides half their difference, and otherwise one abstract fresh singleton represents its best possible contribution.

The 109 single deletions and all 5,886 double deletions were checked. A sharp witness for the one-delete floor drops `(229,114)`; for two-for-one drop also `(19,5)` then reinsert it. In both cases keep free phases `(59,37,257)`; the holes are `1488,1822,2650,3546,3666,3778`.

## Exact replay

Take `Q,U,base,F,prime` from Shannon's pinned verifier. Terms with zero coverage need not be tried if a term with positive coverage exists, since there is no penalty for covering extra holes.

```python
from itertools import combinations
U=sorted(U)
P=[p for p in range(3,2242) if prime(p) and p not in base]
fac={d:[p for p in P if d%p==0] for d in range(1,2242)}
free=(61,71,809)
banned={p:{q%p for q in Q} for p in P+list(free)}
used={p for p,r in F}
own={u:{p for p,r in F if u%p==r} for u in U}

def opts(H,p):
    A={}
    for i,u in enumerate(H):
        r=u%p
        if r not in banned[p]:
            A[r]=A.get(r,0)|(1<<i)
    return sorted(A.values() or [0],key=int.bit_count,reverse=True) or [0]

def best_after(n):
    best=515
    count=0
    for S in combinations(sorted(used),n):
        D=set(S)
        H=[u for u in U if own[u]<=D]
        count+=1
        X,Y,Z=(opts(H,p) for p in free)
        rows=[(0,n-1)]  # for n=2 a fresh singleton covers one leftover
        if n==2:
            C={}
            for i,j in combinations(range(len(H)),2):
                for p in fac[(H[j]-H[i])//2]:
                    r=H[i]%p
                    if (p not in used or p in D) and r not in banned[p]:
                        C[p,r]=C.get((p,r),0)|(1<<i)|(1<<j)
            rows.extend((m,0) for m in C.values())
        rows.sort(key=lambda q:q[0].bit_count()+q[1],reverse=True)
        goal=len(H)-best
        for a in X:
            for b in Y:
                ab=a|b
                if ab.bit_count()+Z[0].bit_count()+rows[0][0].bit_count()+rows[0][1]<=goal:
                    continue
                for t,single in rows:
                    if ab.bit_count()+t.bit_count()+single+Z[0].bit_count()<=goal:
                        break
                    A=ab|t
                    for c in Z:
                        if A.bit_count()+c.bit_count()+single<=goal: break
                        hit=min(len(H),(A|c).bit_count()+single)
                        goal=max(goal,hit)
        best=min(best,len(H)-goal)
    return count,best
assert best_after(1)==(109,6)
assert best_after(2)==(5886,6)
```

These are finite local exchange obstructions for a composite fence. The global cardinality bracket remains 97–109; none of these tests proves simultaneous primality of the marks.
