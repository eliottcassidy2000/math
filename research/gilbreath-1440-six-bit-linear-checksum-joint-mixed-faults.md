# Six bits are exact for the XOR-linear checksum with mixed faults anywhere

For the [1440 witness](https://github.com/eliottcassidy2000/math/blob/dd9a12762ec2a4ed8bc322b6787a7698b3f5a73b/research/gilbreath-cap43-phase-menu-1440-certificate.md), take six phase reads and check bits depending on the seven-bit switch word. Allow one wrong coordinate and one announced erasure *anywhere*, including the checksum bits. This extends [Euler's joint one-error check](https://github.com/eliottcassidy2000/math/blob/2016aa9f8e82592f0a6183596dd4c0c6d40c052f/research/gilbreath-1440-four-bit-joint-phase-checksum-error.md). The exact XOR-linear budget is **six bits**. For nonlinear encoders this gives a six-bit upper bound; only a five-bit lower bound is asserted.

Use the seven six-bit labels, in increasing switch-bit order,
```
25,31,28,26,7,50,14
```
and XOR the active labels. The kernel is {0,15}. For total fault budget three, combined interword distance must be at least four. Define d(u) as the minimum six-phase distance of any two successful tapes whose word labels differ by u. The alphabet of a phase is not required to be binary. Concatenating the checks gives exact distance test d(u)+weight(Lu)≥4 for every nonzero u, which the listed labels satisfy.

Why five linear bits fail: in the easier model where the checksum is trusted, [24 different symbols are already necessary](https://github.com/eliottcassidy2000/math/blob/7dcbd3c32121eee0e9ba50848897246e2d131f00/research/gilbreath-1440-exact-24-symbols-one-error-one-erasure.md). Hence a putative five-bit linear map has rank five and two-dimensional kernel K. Its nonzero kernel elements must all have d≥4; exactly 135 kernels pass that test. For each K, the inverse images of the five weight-one outputs are independent quotient classes whose *minimum* d is at least three. In addition every pairwise sum of those classes must have minimum d at least two, because it maps to weight two. None of the 135 kernels admits such a choice. This tests the full quotient basis, not just the kernel as in the trusted-checksum problem.

## Replay

Use the same `tapes` (successful projected six-phase tuple with its word) as in the [four-bit paper](https://github.com/eliottcassidy2000/math/blob/0a6e958bb50ecff1e6d4f9e2b66f4c62b43d308b/research/gilbreath-1440-four-bit-checksum-one-wrong-phase.md).
```python
from itertools import combinations
from functools import reduce
from operator import xor
d=[6]*128
for (w,a),(v,b) in combinations(tapes,2):
    if w==v:continue
    d[w^v]=min(d[w^v],sum(x!=y for x,y in zip(a,b)))
L=(25,31,28,26,7,50,14)
def check(x):return reduce(xor,(a for j,a in enumerate(L) if x>>j&1),0)
assert all(d[x]+check(x).bit_count()>=4 for x in range(1,128))
assert [x for x in range(128) if check(x)==0]==[0,15]
n=0
for a,b in combinations(range(1,128),2):
    c=a^b
    if c<=b or min(d[a],d[b],d[c])<4:continue
    n+=1
    K=(0,a,b,c)
    R=[min(x^t for t in K) for x in range(128)]
    D={r:min(d[r^t] for t in K) for r in set(R) if r}
    G=sorted(r for r in D if D[r]>=3)
    for X in combinations(G,5):
        S={0}
        for x in X:S|={R[y^x] for y in S}
        assert len(S)!=32 or any(D[R[x^y]]<2 for x,y in combinations(X,2))
assert n==135
```
The additional constraint from potentially corrupt check bits is on low-weight output cosets. Hence the trusted alphabet size alone does not tell us the joint-channel bit budget.
