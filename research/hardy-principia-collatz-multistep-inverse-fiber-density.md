# Replace the reciprocal carry by one representative per multi-step inverse fiber

[Shannon's one-fiber refinement](https://github.com/eliottcassidy2000/math/blob/921070423677c9778279745e799caab855c7b8e1/research/shannon-collatz-critical-prefix-one-inverse-fiber.md) charges distinct accelerated odd endpoints, improving the near-critical logarithmic correction to 3/32. The same argument extends to any fixed depth r, but the canonical representative must minimize the *whole* inverse word, not greedily its individual letters. The interval weight is an exact sum of marked arithmetic-progression densities. [Principia's public inverse-fiber frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction) was used read-only.

Let U be the odd accelerated plus Collatz map. For each positive odd endpoint y coprime to 3, take the smallest x coprime to 3 such that U^r(x)=y. Every inverse step uses x=(2^a y−1)/3 with a≥1. Integral choices have one parity for a, and among the first two choices one gives x coprime to 3 (multiply 2^a by 4 modulo 9). Thus a full inverse path exists with total valuation A≤4r. All admissibility checks for a fixed word, including the final input's coprimality, depend only on y mod 2·3^(r+1).

For a candidate word its starting point is (2^A y−C)/3^r, with 0<C/2^A≤(3/2)^r−1 by summing the preceding powers and using a≥1 at every step. Therefore for y sufficiently large in its residue class, any larger total valuation gives a larger start, uniformly even for arbitrarily large A. Among the finitely many minimum-budget words choose largest C. The canonical start in each endpoint class is then one progression of step 6·2^A. Distinct such progressions are disjoint (uniqueness of the actual forward endpoint), up to finitely many exceptions. If h_r(A) counts endpoint classes with each minimum budget, the canonical density is exactly
```
δ_r = Σ_A h_r(A)/(6·2^A).
```
This yields the following checked densities:
```
r   1       2        3         4          5
δ   9/32    61/256   419/2048  1463/8192  5181/32768
```

A nonrepeating orbit uses distinct r-step odd endpoints. Replace each odd input except the first by the smallest coprime representative of its fiber; for a strictly finite prefix ignore its last r odd inputs or absorb their reciprocals into O_r(1). The replaced inputs are distinct and their reciprocal sum is at most δ_r log(T+1)+O_r(1) by the progression count. The exact log-product therefore gives a correction (δ_r/3)log(T+1)+O_r(1). At depth five this is **1727/32768 ≈ 0.0527038574**, compared with 3/32 at depth one. This is a repetition criterion, not a cycle exclusion or a claim about the limiting density as r increases.

## Integer replay

```python
from fractions import Fraction
from functools import lru_cache
from collections import Counter

@lru_cache(None)
def budget(y,r,cap):
    if r==0: return 0
    best=10**6
    for a in range(1,cap-r+2):
        v=(1<<a)*y-1
        if v%3 or (v//3)%3==0: continue
        best=min(best,a+budget(v//3,r-1,min(cap-a,best-a-1)))
    return best
expected=[Fraction(9,32),Fraction(61,256),Fraction(419,2048),
          Fraction(1463,8192),Fraction(5181,32768)]
for r,want in enumerate(expected,1):
    H=Counter(budget(y,r,4*r) for y in range(1,2*3**(r+1),2) if y%3)
    assert max(H)<=4*r
    assert sum(Fraction(h,6<<a) for a,h in H.items())==want
```
