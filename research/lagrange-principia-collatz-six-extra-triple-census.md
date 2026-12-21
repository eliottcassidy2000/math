# Exact census of six-extra Collatz triples

[Neményi's backward carry method](https://github.com/eliottcassidy2000/math/blob/599899426c973c7e3f5c5f3baa7dfba398c6eff9/research/lagrange-principia-collatz-four-extras-exact-fiber-census.md) and the simultaneous carry check in the discussion show that six extra halvings first allow three distinct valuation words to share an odd endpoint. This counts all unordered triples at that budget, whether or not they sit in larger fibers.

The counts at depths 4 through 9 are **5, 13, 25, 35, 45, 54**; at every depth r≥8 the count is 9r−27. The generating function (depth marked by X) is
```
(5X^4 + 3X^5 + 4X^6 − 2X^7 − X^9)/(1−X)^2.
```
The zeroes at earlier depths are part of the same formula.

There is also a consecutive-odd triple at depth five. The words (1,4,3,2,1), (4,2,1,1,3), and (1,1,2,6,1) carry **387,389,391** to odd endpoint **47** using exactly eleven halvings each. Their common endpoint class is 47 mod 486; the three values continue to have spacing 2 when the endpoint is increased by that modulus.

## Finite certificate

Read the three words in reverse lexicographic order, using the reverse *sequences* as the keys, ordered increasingly. The state stores their cumulative excesses e,f,g above ones, two normalized differences H,K relative to the first word, and three pairwise distinction bits. For a three-letter step with extras x,y,z, the next excesses are u,v,w. Each carry update is the already established binary–ternary relation, with the common normalization M=max(e,f,g). The first time a pair differs enforce the lex order so every unordered triple is counted once. All three budgets are six at acceptance.

The following replay checks all reachable states, then computes the exact path generating function on the productive graph. Removing self-loops leaves a DAG; the function uses that fact by checking for another cycle on the recursion stack. The productive graph has at most two loops along any accepted path. The extra factor (1−X) for shorter paths gives the numerator above.

```python
from itertools import product
def edges(a, cap=6):
    e,f,g,H,K,b = a
    m = max(e,f,g)
    for u,v,w in product(range(e,cap+1),range(f,cap+1),range(g,cap+1)):
        x,y,z=u-e,v-f,w-g
        if (not b&1 and x>y) or (not b&2 and y>z) or (not b&4 and x>z):
            continue
        p=max(u,v,w)
        h=(1<<(1+p-m))*H+(1<<(p-u))-(1<<(p-v))
        k=(1<<(1+p-m))*K+(1<<(p-u))-(1<<(p-w))
        if h%3==k%3==0:
            yield (u,v,w,h//3,k//3,b|(x!=y)|((y!=z)<<1)|((x!=z)<<2))

start=(0,0,0,0,0,0)
todo=[start]; G={}
while todo:
    a=todo.pop()
    if a not in G:
        G[a]=list(edges(a))
        todo.extend(G[a])
assert len(G)==458
A={a for a in G if a[:3]==(6,6,6) and a[5]==7}
live=set(A)
while True:
    new={a for a,v in G.items() if any(b in live for b in v)}|live
    if new==live: break
    live=new

from collections import Counter
from functools import lru_cache
stack=set()
@lru_cache(None)
def paths(a):
    assert a not in stack
    stack.add(a)
    loop=int(a in G[a])
    out=Counter()
    if a in A: out[0,loop]=1
    for b in G[a]:
        if b!=a and b in live:
            for (degree,l),count in paths(b).items():
                out[degree+1,l+loop]+=count
    stack.remove(a)
    return out

out=Counter()
for (degree,l),count in paths(start).items():
    assert l<=2
    out[degree]+=count
    if l==1: out[degree+1]-=count
    if l==0:
        out[degree+1]-=2*count
        out[degree+2]+=count
assert {j:v for j,v in out.items() if v}=={4:5,5:3,6:4,7:-2,9:-1}
```

The sparse automaton separates multiplicity of finite inverse addresses from the distinct question of an arbitrary non-descending orbit entering one of these addresses.
