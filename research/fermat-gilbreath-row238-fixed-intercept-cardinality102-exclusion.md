# Fixed row-238 prime fence: 102 paid classes are impossible

The fixed initial wheel leaves 490 even offsets not protected by its 17 base primes and not among the 240 named prime slots. In this model every extra prime pays one class, avoiding all 240 slots. There is no upper limit on the new primes. The [exact integer data](https://github.com/eliottcassidy2000/math/blob/c75dfa08b1d95e45b1f802cc7c02fe5e1bc0c788/research/data/fermat-row238-fixed-budget102-duals.json) prove that at least **103** paid classes are necessary. Combined with the [115-class witness at prime cap 709](https://github.com/eliottcassidy2000/math/blob/2cb2a71a9460863a002bca8ac252ff098e0616de/research/euclid-gilbreath-row238-fixed-integer-fence-cap719.md), the fixed, uncapped paid-count bracket is **[103,115]**. This is not the rephased board, a primality certificate, or a counterexample to Gilbreath.

The board comes from [Euler's exact verifier](https://github.com/eliottcassidy2000/math/blob/273ec634fc91d64be22454fd64e915b0457f5148/research/euler-gilbreath-row238-integral-cap599-exclusion.md). The earlier [unconditioned top-98 dual](./gilbreath-row238-fence-cap733-and-global-cardinality-lower99.md) supplies the method comparison. An improved common integer dual now rules out 100. At 102 there are 14 branch leaves using primes 47, 59, 83, 89; every multi-hole class pattern passes at least one leaf (108 patterns including unused/singleton). The smallest positive exact dual gap is 88,146 in the stored integer weight scale.

To check a leaf, assign nonnegative weights w to the holes and let z ≥ max(w). Charge every paid prime z and, for each prime, at most the excess of its maximal allowed multi-hole class over z. Singletons never require an excess, and all odd primes above 2241 can cover at most one even offset in [0,4482]. Thus total weight covered by a 102-class bank is at most 102z + sum of the excesses. The branch restrictions only constrain the multi-hole choices; omitting a prime or using it as a singleton is legal in every branch. Each leaf's exact bound is below the total required weight. No LP solver is required to verify the result.

Download the linked JSON, save the following as verify.py, and run `python verify.py fermat-row238-fixed-budget102-duals.json`.

```python
from itertools import product
from collections import defaultdict
from math import isqrt
import json,sys
d=json.load(open(sys.argv[1]))
Q=set(d["Q"]); x=d["x"]; base=set(d["base"]); B=d["budget"]
U=[u for u in range(0,4483,2) if u not in Q and all((x+u)%p for p in base)]
assert len(Q)==240 and len(U)==490
C={}
for p in range(3,2242,2):
    if p in base or any(p%j==0 for j in range(2,isqrt(p)+1)):continue
    bad={q%p for q in Q}
    blocks=defaultdict(list)
    for i,u in enumerate(U):
        if u%p not in bad:blocks[u%p].append(i)
    C[p]={r:L for r,L in blocks.items() if len(L)>1}
leaves=[({int(p):set(R) for p,R in f.items()},w,z) for f,w,z in d["leaves"]]
S=sorted(set().union(*(set(f) for f,w,z in leaves)))
# -1 means no multi-hole class at that prime (it may still pay for a singleton).
A=[sorted(C[p])+[-1] for p in S]
assert all(any(all(r==-1 or p not in f or r in f[p] for p,r in zip(S,t))
               for f,w,z in leaves) for t in product(*A))
gaps=[]
for f,w,z in leaves:
    assert len(w)==len(U) and all(type(a)==int and 0<=a<=z for a in w)
    E=sum(max(0,max((sum(w[i] for i in I) for r,I in parts.items()
                    if p not in f or r in f[p]), default=0)-z)
          for p,parts in C.items())
    gaps.append(sum(w)-B*z-E)
assert min(gaps)>0
print(B,len(leaves),S,min(gaps),len(list(product(*A))))

```
