# Global frozen cap-109 reserve minimum for the shift-15 CRT packet

The [previous 560-reserve witness](https://github.com/eliottcassidy2000/math/blob/6b2f372286dbd119ca8ed0e1b1e9a786faee37be/research/gilbreath-shift-fifteen-560-reserves-with-zero-flags.md) is optimal **over all frozen cap-109 base classes for this packet**, not just the known starts or their exchange components. The upper bound on original divisor incidences is **235** by the binary integer-optimization replay below. A separately computed attaining class uses all ten possible double-hit reserve primes. Hence the global frozen minimum against four losses is **560 reserves through 4289**, with zero flag reads. More generally it is **161r−84** for r≥4. This fixes the mark pattern and a single base class in advance; it is not a lower bound for adaptive recourse across an arbitrary family of starts.

## Unrestricted class search

Let E=[0,15,32,54,77,92,125,140,155,170] be the ten marked half-offsets and X the 161 other half-offsets from 1 through 169. For each odd prime p≤109, every residue r avoiding E is an option, with contact set S(p,r)={x in X:x=r mod p}. Choose exactly one option per prime and require every x to be covered. Every such choice is an actual CRT class; the product of the prime moduli with 2 yields an odd representative with no additional compatibility constraint. Conversely each cap-109 cover gives such a binary choice. The objective is the sum of sizes of the selected contact sets (multiplicities count). The per-prime maxima sum to 238, but they cannot all be joined into a cover. The replay solves the full integer problem, independently of the exchange census; HiGHS 1.8.0 returned optimal, primal and dual both −235. This is a reproducible MILP upper bound, not a hand-derived dual certificate.

## From incidence ceiling to storage

With r actual losses each site needs at least r+1 distinct bucket primes when the class is fixed. Every reserve prime above 109 covers at most two sites in this interval, and only the ten primes from 113 through 167 can cover two. Thus k reserve primes supply at most k+10 incidences. The 235 ceiling yields 161(r+1)−235−10=161r−84.

For the independent witness, use the following residue map (of half-offsets) on the base primes and on the ten double-hit reserve primes:
```
{"3":1,"5":1,"7":3,"11":2,"13":11,"17":8,"19":10,"23":7,"29":4,"31":11,"37":10,"41":1,"43":9,"47":18,"53":7,"59":19,"61":14,"67":5,"71":27,"73":39,"79":74,"83":69,"89":18,"97":20,"101":13,"103":44,"107":12,"109":23,"113":3,"127":24,"131":1,"137":31,"139":29,"149":3,"151":17,"157":3,"163":3,"167":1}
```
The least odd start is 117015498247158549708506834451573471528327103, modulo 279734996817854936178276161872067809674997230. Across X the original contact counts have histogram {"1":114,"2":26,"3":16,"4":4,"5":1}; the ten additional primes each cover two sites, and no site has more than five contacts after they are added. Assign all remaining singletons to positive deficits, one per subsequent prime in increasing order. Since these primes exceed the interval diameter and the chosen site is not marked, each is a valid singleton. The first 560 odd primes above 109 end at 4289, so this simultaneously attains the smallest possible stored-prime cap for r=4. Integer witness check and optimization are independent.

## Optimization replay (Python/SciPy)

```python
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import lil_matrix
import numpy as np
P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]
E=[0,15,32,54,77,92,125,140,155,170]
X=[x for x in range(1,170) if x not in E]
I={x:i for i,x in enumerate(X)}
C=[(j,r,[x for x in X if x%p==r]) for j,p in enumerate(P)
   for r in range(p) if all(e%p!=r for e in E)]
A=lil_matrix((len(P)+len(X),len(C)))
for k,(j,r,S) in enumerate(C):
    A[j,k]=1
    for x in S: A[len(P)+I[x],k]=1
a=np.ones(A.shape[0])
b=np.r_[np.ones(len(P)),np.full(len(X),np.inf)]
objective=-np.array([len(S) for j,r,S in C],dtype=float)
res=milp(objective,integrality=np.ones(len(C)),bounds=Bounds(0,1),
         constraints=LinearConstraint(A.tocsr(),a,b),
         options={'mip_rel_gap':0})
assert res.status==0 and round(res.fun)==round(res.mip_dual_bound)==-235
```

## Prime screen extension

Using the [published exchange closure and endpoint screen](https://github.com/eliottcassidy2000/abstract-structures/blob/86da1fa6b2631defef89d1c9c9d8db063cb90fc2/abstract-concepts/gilbreath-shift-fifteen-residue-exchange-components.md), run its same 100,000-index screen on `a3.starts.filter(s=>!new Set(a2.starts).has(s))` instead of `a2.starts`. The 98 additional classes account for 9.8 million starts. Exactly 14,964 pass the preliminary small-prime sieve, then 2,233, 314, 37, 5, 1 and 0 pass the successive first six base-two endpoint filters. That extends the first screen to all 1,046 classes in that archived exchange pool. Passing a base-two filter is not primality certification, but failing it is a rigorous rejection in this range. No ten-prime packet or Gilbreath wall conclusion follows from the storage optimum.

For the independently optimized 235-incidence class above, I also screened indices 0 through 9,999,999 by setting L=10000000 and passing the single start to the same screen. Counts are 15167, 2156, 324, 41, 3, 1, 0, 0, 0, 0, 0. Again none reached six endpoint tests.
