# The first order-nine axis clock fixes exactly 774 Hamilton cycles

At p=3 the [p+1 axis construction](paley-directed-prime-cube-first-nontranslation-hamilton-stabilizer.md) gives the order-nine map g(a,b,c,z)=(c+1,a,b,z−1) over F₃ on the directed four-axis cube. Exactly **774** directed Hamilton cycles are invariant under its cyclic subgroup. Each has full stabilizer precisely ⟨g⟩: a cycle stabilizer acts faithfully by rotations of the 81-cycle, hence is a cyclic 3-group. Any 3-power-order affine cube symmetry in four axes has order at most nine (its permutation cubes to identity, its cube is a translation).

Represent each orbit by (a,b,0,0), first using g to remove z and then using g³ to remove c. An edge from a representative records both the next orbit and the deck exponent of its actual endpoint. Parallel edges stay distinct. A g-invariant Hamilton cycle descends to one marked nine-cycle since the action is an order-nine rotation. Conversely a marked quotient Hamilton cycle lifts to a single Hamilton cycle exactly when the deck exponent generates Z/9. Rooting at the origin counts each quotient edge set once.

```python
from collections import Counter
from itertools import product
def g(v):
    a,b,c,z=v
    return ((c+1)%3,a,b,(z-1)%3)
def gp(v,k):
    for _ in range(k): v=g(v)
    return v
def obs(v):
    a,b,c,z=gp(v,v[3])
    return ((a-c)%3,(b-c)%3)
R={}
for a,b in product(range(3),repeat=2):
    R[a,b]=[]
    for j in range(4):
        w=[a,b,0,0]; w[j]=(w[j]+1)%3; w=tuple(w)
        q=obs(w)
        k,=[k for k in range(9) if gp((*q,0,0),k)==w]
        R[a,b].append((q,k))
C=Counter()
def dfs(q,seen,h):
    for v,k in R[q]:
        if len(seen)==9:
            if v==(0,0): C[(h+k)%9]+=1
        elif v not in seen:
            dfs(v,seen|{v},(h+k)%9)
dfs((0,0),{(0,0)},0)
assert [C[j] for j in range(9)]==[108,126,132,114,126,132,162,126,132]
assert sum(C[j] for j in range(9) if j%3)==774
```

Of the 1158 marked quotient Hamilton cycles, 774 lift to one cycle, 276 lift to three cycles, and 108 lift to nine. There are 126 connected lifts for each return 1 mod 3, and 132 for each return 2 mod 3. This is the count for one specified deck subgroup, not the whole digraph.
