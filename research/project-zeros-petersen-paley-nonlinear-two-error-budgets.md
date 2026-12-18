# Two-error read budgets: the nonlinear Petersen and the Paley nine-clock

Keep the original five-flag Petersen physical bits, with or without the added balance bit. To correct two unknown wrong reports, the optimal number of appended Boolean checks is **4 with balance, 5 without**, compared to [Euler's fixed-XOR minima of 7 and 8](./project-zeros-petersen-two-error-xor-check-minima.md). For [Weil's 18-row Paley nine-flag bank](./project-zeros-nine-flag-signed-cycle-and-puncture-law.md), the exact systematic budgets are **3 Boolean / 3 XOR full**, and **3 Boolean / 4 XOR after any puncture**. The latter are finite exhaustive results for this bank, not for every nine-flag repair.

## Petersen: proof without search

Use supports V_i={∞,i,i+1} and W_i={i,i+1,i+3} mod 5. Two errors require full code distance at least five. At full width the distance-two edges of the Petersen graph need tag distance at least three. If there are only three tags they must be opposite across every edge, impossible on an odd pentagon. With balance removed the spokes V_i W_i need tag distance four. Four tags would therefore make the two whole spoke labels opposite. The other ten edges force the five V_i tags pairwise at distance at least three: the outer pentagon directly, and the inner pentagram because complementation preserves distance. This cannot happen in four bits: translate one tag to zero; the other tags have weights three or four, and any two such distinct tags have distance at most two.

Explicit tags as integers, in order V0,W0,V1,W1,…:
* Full, 4 bits: 0,7,11,4,5,8,2,9,13,3.
* Punctured, 5 bits: 0,15,19,12,5,24,2,25,21,11.

## Paley eighteen rows: certificates and complete replay

As in Weil's proof, order the retained columns by their representatives 0,2,3,8,10,12,13,14,15,18 mod 19, and the rows by 1,…,18. Multiplying rows and columns by nonzero squares preserves the matrix, fixes column 0 and is transitive on the nine other retained columns. Thus the full bank and the two representatives 0,2 suffice.

Feasible tags on rows (Boolean), or check columns (XOR), in the surviving order:

| Bank | Boolean row tags (3 bits) | XOR check columns |
|---|---|---|
| Full | 0,0,1,1,2,0,2,3,4,0,1,2,3,4,1,3,5,2 | 3,0,0,0,1,2,0,4,0,5 (3 bits) |
| Remove 0 | 0,0,3,1,4,5,5,6,0,4,3,6,7,5,2,7,2,6 | 0,0,3,0,0,5,9,10,14 (4 bits) |
| Remove 2 | 0,0,3,1,4,2,5,1,6,4,3,5,2,6,7,3,5,7 | 11,0,0,3,3,4,9,14,4 (4 bits) |

For the lower bounds the algorithm below assigns either a tag to each row or a column to each physical bit. A pair difference support I yields one inequality: XOR of its named labels has Hamming weight at least 5 minus the old distance. This condition is tested as soon as all variables concerned are assigned. Stabilizing the first Boolean tag at zero is lossless by translating all tags. The lower bound for smaller k follows by appending zeros. The exact search is on the explicit design; no classification or random argument is used.

```python
from itertools import combinations
from functools import reduce
from operator import xor
Q = {i*i % 19 for i in range(1,19)}
C = [j for j in range(19) if j not in Q]
def bank(C):
    return [sum((1<<k) for k,j in enumerate(C) if (j-i)%19 in Q)
            for i in range(1,19)]
def constraints(W, n, linear):
    E = set()
    for i,j in combinations(range(len(W)),2):
        delta = W[i]^W[j]
        d = 5-delta.bit_count()
        if d>0:
            E.add((tuple(k for k in range(n) if delta>>k&1)
                   if linear else (i,j),d))
    return E
def exists(W,n,k,linear):
    t = n if linear else len(W)
    E = constraints(W,n,linear)
    touch = [[(I,d) for I,d in E if j in I] for j in range(t)]
    order = sorted(range(t),key=lambda j:(-len(touch[j]),j))
    a = [-1]*t
    def go(h):
        if h==t: return True
        j=order[h]
        for x in range((1<<k) if h or linear else 1):
            a[j]=x
            if all(any(a[i]<0 for i in I)
                   or reduce(xor,(a[i] for i in I),0).bit_count()>=d
                   for I,d in touch[j]) and go(h+1):
                return True
        a[j]=-1
        return False
    return go(0)
for dropped in (None,0,2):
    cols = [c for c in C if c!=dropped]
    W=bank(cols)
    assert not exists(W,len(cols),2,False)
    assert exists(W,len(cols),3,False)
    k=3 if dropped is None else 4
    assert not exists(W,len(cols),k-1,True)
    assert exists(W,len(cols),k,True)
```

These appended checks are independent physical reads of the indicated function, not post-processing of corrupted measurements. They separate these finite row banks and do not imply arithmetic height or descent.


## Fair nonlinear checks: a distinction between puncture sites

Requiring each appended check to be exactly fair gives these sharp Boolean budgets:

| Bank | No fairness requirement | Fair checks only |
|---|---:|---:|
| Petersen full | 4 | 5 |
| Petersen punctured | 5 | 6 |
| Paley full | 3 | 3 |
| Paley delete cycle column 2 | 3 | 3 |
| Paley delete isolated column 0 | 3 | 4 |

Thus the isolated column is singled out by a nonlinear fairness tax, even though both puncture types have the same unconstrained Boolean and fair XOR price. Compare [Weil's independently obtained fair XOR frontier](./project-zeros-nine-flag-fair-xor-two-error-frontier.md). The new findings here concern arbitrary Boolean checks with fair margins.

Fair witnesses, in the same row order as above:

* Petersen full: 0,7,11,4,12,17,19,30,29,26.
* Petersen punctured: 0,15,19,12,5,50,49,62,42,61.
* Paley full: 0,0,1,1,2,0,2,3,4,2,5,5,6,6,7,5,7,7.
* Paley delete 2: 0,0,3,4,5,2,6,1,3,6,7,5,6,4,7,3,0,1.
* Paley delete 0: 0,0,3,1,4,0,5,6,3,8,9,15,14,14,10,15,13,15.

For the three new impossibilities, this search exhausts the entire normalized fair Boolean space. After assigning a prefix, each bit count must still be able to reach half the total. Translating every tag by the first tag preserves this condition on the completed code because each balanced column remains balanced when negated. In the three failing cases it visits respectively 2627, 21548, 455204 nodes, counting the initial empty assignment.

```python
def fair(W,k):
    n=len(W)
    a=[]
    count=[0]*k
    d=[[5-(x^y).bit_count() for y in W] for x in W]
    def run():
        i=len(a)
        if i==n: return True
        for x in range((1<<k) if i else 1):
            if any((x^y).bit_count()<d[i][j] for j,y in enumerate(a)):
                continue
            bits=[(x>>b)&1 for b in range(k)]
            new=[c+u for c,u in zip(count,bits)]
            if any(c>n//2 or c+n-i-1<n//2 for c in new):
                continue
            old=count[:]
            count[:]=new
            a.append(x)
            if run(): return True
            a.pop()
            count[:]=old
        return False
    return run()
pet=[]
for i in range(5):
    j=(i+1)%5
    pet.extend(((1<<5)|(1<<i)|(1<<j),(1<<((i+3)%5))|(1<<i)|(1<<j)))
assert not fair(pet,4)
assert not fair([x&31 for x in pet],5)
assert not fair(bank([c for c in C if c!=0]),3)
```
