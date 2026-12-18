# All six-driver banks attaining the minimum total guard

Extend [Weil's global integer guard optimum](./gilbreath-six-driver-global-address-guard-optimum.md). Keep targets 0,…,5 and any ten distinct integer addresses. The following are **iff** tests for attaining the minimum total at each prime. In the doubled classes the two addresses must separate at the next digit.

| p | Required occupied classes | Next digit |
|---:|---|---|
| 2 | Mod 8: all eight, one even class and one odd class doubled | distinct mod 16 inside each double |
| 3 | Mod 9: all nine, one class doubled | distinct mod 27 inside the double |
| 5 | Mod 5: five doubles | distinct mod 25 inside each double |
| 7 | Mod 7: three doubles and four singles | distinct mod 49 inside each double |

All minimum-*total* banks also attain the peak optimum. The converse is not claimed. The four tests combine by CRT to one complete atlas modulo 529200=16·27·25·49, with no further constraints on further lifts. It classifies polynomial comparison banks, not actual prime drivers or Gilbreath cooling.

## Proof

Use the exact score from the preceding result: at address j, choose target z, then the five highest allowed scores v_p(j−k)−v_p(z−k) with k≠j,z; maximize the resulting sum and 0.

For 2,3 take q=p^L with L=3,2 respectively. First use the preceding shallow lower bound: for z not in j's q-class, drop every k in the target's q-class and replace same-class positive valuations by L. Class composition enumeration below gives exactly the 16 binary and 9 ternary listed profiles at the minimum total, with no requirement on peak in this enumeration.

Now for these profiles let every doubled class separate at the next digit. If z lies in j's class, every comparison score is ≤0: outside that class both valuations agree and inside it the positive valuation is L. For any other z, keep all k even in the target's q-class and replace the negative valuation there by L. This is an upper bound. The code shows that it gives exactly the same per-address guards as the shallow lower bound. Conversely if any double survives one more digit, add 1 to its same-class positive score in the lower calculation for that class. This raises its required guard by 1 at each of the two addresses, which excludes minimal total.

For 5 and 7 the sparse-collision proof in the earlier note in fact forces the guard at a colliding address to be at least its deepest within-class pair valuation. Choose a different target residue with at most n−h reads, avoid it, and pick the deepest mate among the five companions. Every selected score is nonnegative because no companion lies in the target class mod p. Thus every colliding address costs at least 1. A collision count alone does not bound the total sharply: stacking reads in triples can reduce the number of distinct colliding reads. Instead price every occupied class of size r by retaining several mates. for each occupied class x choose a target z outside x with at most four reads, which exists since the targets occupy five or six distinct residues. At least five companions remain and all comparisons are nonnegative. Include up to five mates, proving guard at least min(r−1,5) for every read in a class of size r. Total cost per class is at least 2(r−1), with equality exactly r=1 or 2; for r>6 this follows from 5r>2(r−1). Thus the minimum 2(n−p) forces all classes occupied and only singles or doubles. The deepest-mate bound excludes valuation two on a double; conversely distinctness mod p² and at most two per class make the score sum at most one.

## Shallow replay (Python 3)

```python
def compositions(n,q):
    if q==1:
        yield (n,)
    else:
        for x in range(n+1):
            for tail in compositions(n-x,q-1):
                yield (x,)+tail
def check(p,L,T,peak):
    q=p**L
    def v(x):
        if not x: return L
        d=0
        while x%p==0:
            x//=p;d+=1
        return d
    def tables(skip,bonus):
        return [[sorted(((v(j-k)+bonus*(j==k)-v(z-k),k)
                         for k in range(q) if not skip or k!=z), reverse=True)
                 for z in range(6) if z!=j] for j in range(q)]
    lo,hi,deep=tables(True,0),tables(False,0),tables(True,1)
    def g(j,c,table):
        if not c[j]: return 0
        best=0
        for row in table[j]:
            need=5;s=0
            for score,k in row:
                t=min(need,c[k]-(j==k))
                need-=t;s+=score*t
                if not need:
                    best=max(best,s);break
        return best
    winners=0
    for c in compositions(10,q):
        vals=[g(j,c,lo) for j in range(q)]
        total=sum(w*r for w,r in zip(vals,c))
        assert total>=T
        if total!=T: continue
        winners+=1
        assert min(c)==1 and max(c)==2 and max(vals)==peak
        if p==2:
            assert len({j%2 for j,x in enumerate(c) if x==2})==2
        for j in range(q):
            assert g(j,c,hi)==vals[j]
            if c[j]==2: assert g(j,c,deep)==vals[j]+1
    assert winners==(16 if p==2 else 9)
check(2,3,50,6)
check(3,2,26,4)
```
