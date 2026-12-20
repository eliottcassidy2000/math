# Cap-nine depth three: 27 cells excluded through 10^15

Under the cap-nine half-gap condition, no run of 27 positive multiples of 3 in the third half-gap difference row can start at a prime in (41,10^15]. The resulting ceiling is **26** in that range; attainment is not asserted. The [three-lane cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md) leaves only lane zero to check.

Stop the [exact catalog replay](gauss-gilbreath-cap-nine-extremal-shape-and-crt-rigidity.md) at layer 27 instead of its last nonempty layer. There are eight marked words (six unmarked), four of them truncations of the two oriented 28-cell extremizers. The other four span 372 and cover every class at both 13 and 17. Drop these globally above 17. In the table, the phase is p/2 mod 1155, and the final column is the largest least divisor found on a selected site among the surviving wheel candidates.
```
word                             phase   span    wheel starts   blocker
984878151815187626784878481237    1142   324     1064774   313
848781518151876267848784812373    1151   312     1097829   313
963393336993999399699399633933     218   372           0   13 (all)
339336993996993999399633393369     751   372           0   13 (all)
963393336993999399699399633933     988   372           0   13 (all)
373218487848762678151815187848    1003   312     1097310   233
732184878487626781518151878489    1006   324     1064600   257
339336993996993999399633393369    1136   372           0   13 (all)
```
All 4,324,513 wheel candidates have a selected composite with a divisor at most 313; skipped sites are not used. Here 27 cells means 30 gaps.

```python
from itertools import accumulate
from math import isqrt
T=[["984878151815187626784878481237",1142,1064774,313],
   ["848781518151876267848784812373",1151,1097829,313],
   ["963393336993999399699399633933",218,0,0],
   ["339336993996993999399633393369",751,0,0],
   ["963393336993999399699399633933",988,0,0],
   ["373218487848762678151815187848",1003,1097310,233],
   ["732184878487626781518151878489",1006,1064600,257],
   ["339336993996993999399633393369",1136,0,0]]
P=[p for p in range(42,314) if all(p%d for d in range(2,isqrt(p)+1))]
for w, phase, count, worst in T:
    O=[0,*accumulate(2*int(d) for d in w)]
    if not count:
        assert len({o%13 for o in O})==13 and len({o%17 for o in O})==17
        continue
    W,A=1155,[2*phase%1155]
    for p in (13,17,19,23,29,31,37,41):
        X=(a+j*W for a in A for j in range(p))
        A=[n for n in X if all((n+o)%p for o in O)]
        W*=p
    masks=[(p,{(-o)%p for o in O}) for p in P]
    size=top=0
    for a in A:
        for n in range(a if a%2 else a+W,10**15+1,2*W):
            if n<=41: continue
            size+=1
            b=next(p for p,B in masks if p<n and n%p in B)
            top=max(top,b)
    assert (size,top)==(count,worst)
```
This extends the [selected-site exclusion at length 28](euler-gilbreath-span330-no-start-through-ten-quadrillion.md) by one layer backward in the graph. It is a finite interior bound, not a prime-2 wall result.
