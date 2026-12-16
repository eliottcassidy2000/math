# An odd fourth Newton payment requires span 20

For disjoint finite sets A,B of integer sites let the payment at grade j be the difference of their sums of binomial(x,j). Assume the first four payments (grades 0 through 3) vanish. If the grade-four payment is odd, the diameter of A∪B is at least **20**. At diameter 20 there is just one unordered pair up to translation:
```
A = 0, 4, 6, 8, 12, 14, 16, 20
B = 1, 3, 5, 9, 11, 15, 17, 19
```
It pays +165 in the displayed orientation, and reflection through the midpoint preserves both masks. This is a statement about the *first odd payment*, not the first unit payment or an available translation on a reserved board.

The [sixteen-flip lower bound](https://github.com/eliottcassidy2000/math/blob/e2fca3211d07fff82c230e2f66031e4768c182cb/research/gilbreath-odd-quartic-unit-exact-sixteen-flips.md) permits only sizes 8–10 per side in an interval of 20 or 21 sites. Here is a standalone replay of that reduction and the remaining census. Translation leaves the first nonzero payment unchanged by the binomial convolution identity. Equality of lower moments is equivalent to equality of sizes and sums of the first three powers. For at most seven per side, pad to seven with zeros and reduce mod 16; odd grade four requires a difference of 8 in the fourth-power sums, since 24 times the grade-four payment equals the fourth-power difference. The residue census rules this out. For the exact integer census let D store, for each triple of power sums, the previously visited subsets split by grade-four parity. Cross-parity disjoint pairs are exactly the witnesses. Expansion from 20 to 21 sites does not introduce a translation ambiguity for a diameter-20 pair, since it must use both endpoints. The witness is also a cubic switch opposed to its translate by 11, as in the [length-ten separated bank](https://github.com/eliottcassidy2000/math/blob/b4a8f6ec31e303655be79774512e1f27e9e6bcde/research/gilbreath-two-slab-first-odd-quartic-length-ten.md); the census here does not assume two slabs, spacing, or quotas.

```python
from collections import defaultdict
from itertools import combinations, combinations_with_replacement
from math import comb

def key(A):
    return tuple(sum(x**j for x in A) for j in (1,2,3))

R={}
for A in combinations_with_replacement(range(16),7):
    k=tuple(x%16 for x in key(A))
    t=sum(x**4 for x in A)%16
    assert R.setdefault(k,t)==t

def census(n,k):
    D=defaultdict(lambda:[[],[]])
    ans=[]
    for A in combinations(range(n),k):
        m=sum(1<<x for x in A)
        q=sum(comb(x,4) for x in A)
        L=D[key(A)]
        for u,p in L[1-(q&1)]:
            if not m&u: ans.append((sorted((u,m)),abs(p-q)))
        L[q&1].append((m,q))
    return ans

for k in (8,9,10): assert not census(20,k)
assert census(21,8)==[([690730,1134929],165)]
for k in (9,10): assert not census(21,k)
```
The six integer censuses visit 1,328,822 subsets. At width 20 all three return zero; at width 21 their counts are 1, 0, 0. The invariance and uniqueness apply to arbitrary unreserved integer sites. They do not assert that the witness's eight add and eight remove signs occur on any particular frozen chart.
