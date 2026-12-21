# The eight-site crown has a sharp 12×12 all-one edit block with distinct shores

The [balanced same-shore theorem](https://github.com/eliottcassidy2000/math/blob/a2a9148a325fc0190fa143efab77ba6492626a55/research/shannon-gilbreath-crown-optimal-balanced-boolean-surgery-bank.md) gives 11 at K=8,m=3. Dropping the same-address requirement gives 12×12, and no all-one rectangle with independently editable shores admits more than 144 bits in total.

Take the row cap (3,4,5) and column cap (5,4,3). All cross sums satisfy the strict Hall condition coordinatewise. Use the following row addresses and swap first and third coordinates for the column addresses:
```
125 035 044 143 215 134 224 233 242 314 323 332
```
The Vandermonde hexagon basis of the zero-marginal lattice has columns indexed by degree-five monomials. On the displayed rows, integral elimination with unit pivots in lexicographic column order certifies a split surjection onto Z^12. Hence choose hidden basis vectors evaluating to the 12 respective unit coordinates and choose a complement of their common read kernel. The visible bases can separately be made to vanish on every marked coordinate by subtracting those hidden vectors, without changing their marginals. Do this independently on each shore. Any binary pattern toggled from 1 to 0 now splits off as a separate block and leaves the original core, including 44, unchanged.

For optimality, cap each coordinate on the row shore by its actual maximum c_i. Every compatible column is coordinatewise at most 8−c_i. Let R(c) be the rational rank of coefficient reads on all degree-eight monomials bounded by c, restricted to the hexagon kernel. The product of the two bank sizes is bounded by R(c)R(8−c). Exhaustive exact elimination over the 729 triples gives maximum 144, achieved only by permutations of (3,4,5). This proves the optimum within all-one hereditary edit rectangles; mixed zero-one unedited blocks are outside the claim.

## Replay (Python 3)

```python
from itertools import product
from math import gcd
def comp(n):
    return [(a,b,n-a-b) for a in range(n+1) for b in range(n+1-a)]
sh = {(2,1,0):1,(2,0,1):-1,(1,2,0):-1,
      (1,0,2):1,(0,2,1):1,(0,1,2):-1}
def reads(A):
    return [[sh.get(tuple(x-y for x,y in zip(a,b)),0)
             for b in comp(5)] for a in A]
def rank(R, unit=False):
    t=0
    for j in range(21):
        k=next((k for k in range(t,len(R))
                if (abs(R[k][j])==1 if unit else R[k][j]!=0)),None)
        if k is None: continue
        R[t],R[k]=R[k],R[t]
        for k in range(t+1,len(R)):
            if R[k][j]:
                r=[a*R[t][j]-b*R[k][j] for a,b in zip(R[k],R[t])]
                g=1 if unit else gcd(*r) or 1
                R[k]=[a//g for a in r]
        t+=1
    return t
caps=list(product(range(9),repeat=3))
R={c:rank(reads([a for a in comp(8)
                 if all(x<=y for x,y in zip(a,c))])) for c in caps}
assert max(R[c]*R[tuple(8-x for x in c)] for c in caps)==144
assert [c for c in caps if R[c]*R[tuple(8-x for x in c)]==144] == [
    c for c in caps if sorted(c)==[3,4,5]]
marks=[tuple(map(int,w)) for w in
       '125 035 044 143 215 134 224 233 242 314 323 332'.split()]
assert rank(reads(marks),unit=True)==12
```

The gain is 23 arbitrary directed cells over the best same-shore square. This is a finite support-table theorem, not prime-tape realization.
