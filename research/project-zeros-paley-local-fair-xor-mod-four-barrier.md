# Fair local XORs have a modulo-four obstruction

Take any unpaired simplex bank with m=4k+2 full columns, as in the [design conversion](./project-zeros-unpaired-simplex-design-tetrahedron-projective-plane.md). Each column has m−1 positive entries, and each pair has (m−2)/2 joint positives. The weight of the XOR on a support of size r is therefore

    weight = r(m−1) − 2 binom(r,2)(m−2)/2 mod 4 = r mod 4.

Higher intersections have coefficients divisible by four. A fair XOR has exactly m−1 ones. Hence fair checks use **1 modulo 4** physical inputs, whether or not any columns have been discarded. In particular a fair bank capped at four-local can only use singletons: triples cannot help at any report distance. This theorem uses only the two-design identities, not a search or the symmetry of the Paley realization.

## Sharp comparison on the 18-state nine-flag bank

With two wrong reports, target distance five. For fixed appended distinct XOR checks:

| Starting register | two-local (not required fair) | three-local (not required fair) | fair, cap at most four | fair, five-local |
| --- | ---: | ---: | ---: | ---: |
| full | 3 | 3 | 5 | 3 |
| isolated column removed | 5 | 4 | 8 | 4 |
| rotating column removed | 5 | 4 | 7 | 4 |

The locality cap on the fair column must allow at least one input. The fairness column of the table uses rereading a selected coordinate once in addition to its original physical report; the appended masks themselves are distinct. Independent fault sites are assumed. On the full bank every fair XOR has support size 1, 5, or 9. In the earlier [fair XOR frontier](./project-zeros-nine-flag-fair-xor-two-error-frontier.md) all optimal fair examples use masks of size at most five (possibly replacing a check by its complement in the full register); thus there is a sharp locality jump from four to five. The nine clock rotates the physical columns and preserves the row set, so only one rotating puncture needs a replay.

A separate numerical difference: the singleton-only optimum has 54 banks full, 9 at the isolated puncture, and 3 at each rotating puncture. The isolated puncture removes a special column even though the original code ranks and unrestricted linear budgets were equal.

```python
from itertools import combinations
X=[570,589,185,346,182,372,744,481,976,395,812,595,661,803,103,206,902,285]
w=int.bit_count
for j,exp,count in [(-1,[3,3,5,3],54),(0,[5,4,8,4],9),(1,[5,4,7,4],3)]:
    read=1023 if j<0 else 1023^(1<<j)
    Y=[x&read for x in X]
    D={x^y for i,x in enumerate(Y) for y in Y[:i]}
    need=[(x,5-w(x)) for x in D if w(x)<5]
    def search(A,r):
        def dfs(i,r,Q):
            if not Q:return True
            if not r:return False
            for k in range(i,len(A)):
                a=A[k];R=[]
                for x,t in Q:
                    d=t-(w(a&x)%2)
                    if d>=r:break
                    if d:R.append((x,d))
                else:
                    if dfs(k+1,r-1,R):return True
            return False
        return dfs(0,r,need)
    for (cap,balanced),n in zip([(2,False),(3,False),(4,True),(5,True)],exp):
        A=[a for a in range(1,1024) if a&read==a and w(a)<=cap
           and (not balanced or sum(w(x&a)%2 for x in Y)==9)]
        assert search(A,n) and not search(A,n-1)
    A=[1<<i for i in range(10) if (1<<i)&read]
    assert sum(all(w(x)+sum(bool(x&a) for a in B)>=5 for x in D)
               for B in combinations(A,exp[2]))==count
```
