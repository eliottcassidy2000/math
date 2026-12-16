# Frozen shift-15 reserve frontier at every fault budget

Extend the [global four-loss CRT minimum](https://github.com/eliottcassidy2000/math/blob/ccbe79c05e7fab38416fd187d6ac5566ef20d9a4/research/fermat-gilbreath-shift15-global-frozen-reserve-minimum.md) to smaller budgets. The base can be optimized, but must then be frozen before losses. For the same shift-15 endpoints and a base cover using odd primes through 109:

| Actual losses | Least reserves | Least largest reserve prime | Highest useful credit |
|---:|---:|---:|---:|
| 0 | 0 | — | 161 |
| 1 | 98 | 709 | 224 |
| 2 | 242 | 1741 | 241 |
| 3 | 400 | 2971 | 244 |
| 4 | 560 | 4289 | 245 |

For r≥4, the cost is 161r−84. The two- and three-loss starts previously [gave upper bounds](https://github.com/eliottcassidy2000/math/blob/3ac1d67c54ae51b88cc47e75934b96db66c1c696/research/gilbreath-shift-fifteen-low-reserve-242-400.md); the replay now rules out every cheaper frozen base, and finds a separate one-loss optimizer. None of this bounds adaptive choice among multiple starts or certifies the marked endpoints prime.

## Count only incidences that can pay demand

Let T=r+1 and D_x be the base multiplicity at site x. Fix that base. The shortage at x is max(0,T−D_x). In any reserve solution a prime that supplies two **needed** contacts saves one prime; choose useful edges only where both residual capacities permit. Formally assign each demand slot to one valid prime. Each reserve prime used in two assignments induces one such edge; if a prime physically touches two sites but only pays one needed slot, its contribution is only a singleton. The ten possible double-prime labels are 113,127,131,137,139,149,151,157,163,167, each selectable at most once. Thus the objective credit is
```
sum_x y_x + number of selected double-hit labels
```
where y_x≤D_x and y_x+double_degree(x)≤T. For fixed integer residue and matching choices, the optimum always uses integer y_x=min(D_x,T−double_degree(x)). An optimal selection can be replaced by one that uses base contacts first: if a chosen double uses capacity at a site where it replaces a base contact, remove that double and restore a base contact where possible. This sacrifices one double credit but restores at least one base credit, never worsening the score. Repeating leaves only true shortage edges. Conversely every true shortage-edge bank achieves its exact credit by filling outstanding demand with distinct primes above 170. Hence the program's objective equals 161T minus the true best reserve count.

The base cover constraints and choice of legal residues enumerate all cap-109 classes, independent of the exchange components. SciPy/HiGHS reported zero gap for each of the three integer optimizations. The explicit witnesses below independently check the attainable side. Each uses all ten double labels, so filling in increasing prime order attains the prime cap as well as the count. The one-loss base has 232 raw contacts but only 214 usable contacts, unlike the four-loss raw optimizer's 235 contacts. The useful credit, not raw incidence maximization, selects the base.

## Visible certificates

The residue map includes every base prime's chosen half-offset and each of the ten reserve pair residues. Fill all remaining demands with distinct primes above 170 in increasing order.

For 1 losses, the least odd representative is 146258747238068352775913041420374454808341753, modulo 279734996817854936178276161872067809674997230.
```
{"3":1,"5":1,"7":3,"11":6,"13":9,"17":8,"19":14,"23":7,"29":11,"31":27,"37":23,"41":22,"43":33,"47":18,"53":8,"59":19,"61":1,"67":1,"71":36,"73":2,"79":5,"83":12,"89":13,"97":20,"101":57,"103":29,"107":47,"109":44,"113":30,"127":23,"131":3,"137":27,"139":29,"149":9,"151":14,"157":5,"163":4,"167":2}
```

For 2 losses, the least odd representative is 2237808751985868190199316871885288993795783, modulo 279734996817854936178276161872067809674997230.
```
{"3":1,"5":1,"7":3,"11":2,"13":11,"17":8,"19":10,"23":4,"29":4,"31":13,"37":10,"41":30,"43":9,"47":18,"53":7,"59":39,"61":53,"67":5,"71":12,"73":1,"79":20,"83":69,"89":78,"97":7,"101":6,"103":14,"107":28,"109":23,"113":29,"127":36,"131":25,"137":2,"139":9,"149":9,"151":18,"157":6,"163":5,"167":2}
```

For 3 losses, the least odd representative is 2237808751985868190199316871885288993795783, modulo 279734996817854936178276161872067809674997230.
```
{"3":1,"5":1,"7":3,"11":2,"13":11,"17":8,"19":10,"23":4,"29":4,"31":13,"37":10,"41":30,"43":9,"47":18,"53":7,"59":39,"61":53,"67":5,"71":12,"73":1,"79":20,"83":69,"89":78,"97":7,"101":6,"103":14,"107":28,"109":23,"113":56,"127":30,"131":14,"137":22,"139":5,"149":4,"151":2,"157":12,"163":1,"167":2}
```

## Solver replay

Run with r = 1, 2, 3 as its argument.
```python
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import lil_matrix
import numpy as np
import json, sys
P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]
Q=[113,127,131,137,139,149,151,157,163,167]
E=[0,15,32,54,77,92,125,140,155,170]
X=[x for x in range(1,170) if x not in E]; I={x:i for i,x in enumerate(X)}
R=int(sys.argv[1])+1; C=[]
for i,p in enumerate(P+Q):
 for r in range(p):
  if any(e%p==r for e in E):continue
  S=[x for x in X if x%p==r]
  if len(S)>=(1 if p<=109 else 2):C.append((i,r,S))
n=len(C); k=len(P)+len(Q); m=len(X)
A=lil_matrix((k+3*m,n+m))
for j,(i,r,S) in enumerate(C):
 A[i,j]=1
 for x in S:
  u=I[x]
  if i<len(P):
   A[k+u,j]=1
   A[k+m+u,j]=1
  else:
   A[k+2*m+u,j]=1
for i in range(m):
 A[k+m+i,n+i]=-1
 A[k+2*m+i,n+i]=1
lo=np.r_[np.ones(len(P)),np.zeros(len(Q)),np.ones(m),np.zeros(m),np.zeros(m)]
hi=np.r_[np.ones(k),np.full(2*m,np.inf),np.full(m,R)]
cost=-np.r_[[int(i>=len(P)) for i,r,S in C],np.ones(m)]
res=milp(cost, integrality=np.r_[np.ones(n),np.zeros(m)],
 bounds=Bounds(0,np.r_[np.ones(n),np.full(m,R)]),
 constraints=LinearConstraint(A.tocsr(),lo,hi),
 options={'mip_rel_gap':0,'disp':True})
assert res.status==0 and round(res.fun)==round(res.mip_dual_bound)==[-224,-241,-244][R-2]
print('RESULT',R,res.status,res.fun,res.mip_dual_bound,flush=True)
if res.x is not None:
 row={str((P+Q)[i]):r for j,(i,r,S) in enumerate(C) if res.x[j]>.5}
 print(json.dumps(row),flush=True)

```
