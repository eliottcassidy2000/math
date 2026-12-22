# Between 10 and 12 trusted symbols correct one wrong phase

The [four-bit checksum](https://github.com/eliottcassidy2000/math/blob/0a6e958bb50ecff1e6d4f9e2b66f4c62b43d308b/research/gilbreath-1440-four-bit-checksum-one-wrong-phase.md) left the nonbinary alphabet question open. For the displayed cap-43 witness, the exact correction graph has 128 vertices and 1560 edges. Its independence number is exactly 14, so at least ceil(128/14)=10 trusted symbols are needed. An explicit 12-coloring gives an upper bound. This concerns an unannounced wrong read in one of the six phases; the separately stored checksum is trusted.

## Reproducible certificate

Generate the neighbor sets E from the linked four-bit paper. This maximal-independent-set replay uses the complement graph: greedy color classes in a candidate induced subgraph of the complement give a rigorous upper bound for the remaining clique size. The order is reversed so that the color count available to bound a branch decreases as earlier branches remove vertices.

```python
from itertools import combinations
N=128
assert sum(map(len,E))==3120
C=[6,4,9,10,10,1,3,0,2,7,6,8,5,9,2,1,2,8,5,2,11,5,8,6,9,3,1,11,7,0,0,5,8,0,1,11,9,2,0,8,11,1,10,6,4,10,7,3,10,7,3,9,4,3,1,10,8,5,0,2,6,11,5,4,0,9,1,3,8,3,6,2,1,5,5,9,6,11,11,10,4,11,11,0,9,7,7,9,6,10,8,6,1,2,4,3,7,10,3,2,11,6,5,4,9,3,4,0,0,7,2,1,0,1,7,5,5,8,2,0,2,4,11,8,3,9,10,6]
assert len(set(C))==12
assert all(C[i]!=C[j] for i in range(N) for j in E[i])
I=[127,102,116,104,88,91,71,50,57,22,37,65,12,10]
assert all(y not in E[x] for x,y in combinations(I,2))
full=(1<<N)-1
A=[full ^ ((1<<i)|sum(1<<j for j in E[i])) for i in range(N)]
nodes=0
def has_fifteen(P,k):
    global nodes
    nodes+=1
    Q=P; order=[]; bounds=[]; c=0
    while Q:
        c+=1
        S=Q
        while S:
            b=S&-S; i=b.bit_length()-1
            order.append(i); bounds.append(c)
            Q^=b
            S&=~(b|A[i])
    for i,c in reversed(list(zip(order,bounds))):
        if k+c<15: return False
        if k==14: return True
        if has_fifteen(P&A[i],k+1): return True
        P^=1<<i
    return False
assert not has_fifteen(full,0)
```

The arbitrary color labels in C have no arithmetic meaning. The result separates the number of trusted symbols from the binary encoding cost. It does not decide whether 10 or 11 symbols suffice, and makes no primality claim.
