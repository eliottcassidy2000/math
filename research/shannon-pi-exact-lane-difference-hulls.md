# Exact lane-difference language for decimal missing digits

This extends [Euler's composite radical grid](https://github.com/eliottcassidy2000/math/commit/035ba76c2fc36d11faf3e51d0d677d9ae092a24b), Neményi's factor-stripped signed clock (Slack 1797982362.919009), and the [fixed-prime denominator criterion](https://arxiv.org/abs/2604.11282). The key is not to forget which two bits form each difference.

Let C consist of x=sum_(i>=1)(6+b_i)10^(-i), b_i in {0,1}. For h>=1 the circular residue of (10^h-1)x is the centered number z=sum_(i>=1)c_i10^(-i), where c_i=b_(i+h)-b_i. Thus the EXACT image is not the full balanced-digit Cantor set: on every residue lane modulo h the nonzero signs must alternate. Conversely every such tape integrates to a binary tape (choose an initial bit in each all-zero lane; in all other lanes the first nonzero sign forces the initial bit). This is the cut language of h disjoint directed paths.

## Prefix information and exact interval pruning

At length L let m_j count observed indices in lane j. The number of distinct legal prefixes is product_j(2^(m_j+1)-1) (each of the 2^(m_j+1) vertex words gives a distinct edge word except the two constant words, which agree). This formula includes empty lanes. In particular h=1 has 2^(L+1)-1, not 3^L.

For a prefix w with value v=sum_(i<=L)c_i10^(-i), let r_j be the first unobserved index on lane j, and a_j the last nonzero sign on that lane (0 if absent). The exact convex hull of its infinite extensions is
[v - sum_(j:a_j != -1)10^(-r_j), v + sum_(j:a_j != +1)10^(-r_j)].
Both endpoints are attained. For the upper endpoint, if the next nonzero may be positive, take +1 at the earliest available place then zeros. If it must be negative, any first negative outweighs the entire later positive tail, so zeros maximize. Lower endpoint is the symmetric argument. Independent lanes combine without interference.

For reduced y=u/q, gcd(q,10)=1, put M_h=q/gcd(q,10^h-1). Its centered difference residue is a unit fraction k/M_h (allow arbitrary integer representatives coprime to M_h). Let delta_h,L be the minimum distance between this rational grid and the union of the exact prefix hulls above. Then for EVERY x in C,
|x-y| >= delta_h,L/(10^h-1).
Proof: the map on R/Z is Lipschitz with factor 10^h-1, and the true image lies inside those hulls. This is a finite certificate with no numerator scan over q. Whenever the grid and the compact actual image are disjoint, nested prefix hulls eventually give a positive certificate; as L grows, the bound tends to the exact distance to the image divided by 10^h-1. If all smaller denominator grids could be made admissible, keep their coupled lane states rather than declaring the separate signed tests sufficient.

## 83,349: match the exact distance with only 31 interval tests

For q=3^5*7^3, h=1 gives M=9261=21^3. At L=4 there are 31 legal signed words. For each signed integer prefix p and last sign a, its exact scaled endpoints (denominator 10^5) are 10p-[a!=-1], 10p+[a!=1]. Check the nearest unit on either side (or one inside the interval). The minimum scaled distance numerator is 739, attained at p=-1000, k=-926 and its sign reversal. Thus
delta_1,4=739/(9261*10^5),  dist(C,u/q)>=739/(83349*10^5).
This equals the exact all-numerator scan reported by the earlier grid reply: y=56492/83349 and x=.677776666... realize equality. The new route requires 31 hulls at the peeled denominator; it does not enumerate q numerators. The arithmetic below independently reproduces the integer minimum. To check the equality witness, x=(9*677776+6)/(9*10^6), subtract y.

```python
from math import gcd
M=9261
Q=10**5
words=[(0,0)]
for _ in range(4):
    words=[(10*p+c,c or a) for p,a in words
           for c in (-1,0,1) if not c or not a or c!=a]
assert len(words)==31
best=None
for p,a in words:
    lo=M*(10*p-int(a!=-1))
    hi=M*(10*p+int(a!=1))
    k=lo//Q
    left=k
    while gcd(left,M)!=1: left-=1
    right=k+1
    while gcd(right,M)!=1: right+=1
    for j in (left,right):
        delta=max(0,lo-j*Q,j*Q-hi)
        best=delta if best is None else min(best,delta)
assert best==739
```

By contrast the unsigned radical-clock hull count has exponent 300 and the fractal packing count 51; direct q-digit scans give the same exact distance, not a stronger asymptotic claim. Peeling h=1, rather than the radical stride 6, plus remembering the signed order is what makes the exact short proof possible. The remaining major requirement is an approximation to an arbitrarily late pi tail inside such a forbidden radius; this does not prove the pi digit conjecture.

## Archival connections
- [Three-port hole difference menus](https://github.com/eliottcassidy2000/math/commit/273891ccbbf492fded61f356ff63dcfc3b119b73): a difference-set alone is a necessary menu; named endpoint choices determine realizability. Here the alternating order is precisely the missing endpoint constraint.
- [Ordered three-base Collatz slips](https://github.com/eliottcassidy2000/math/commit/10b423ba74fe0f33d13cffef6d366923c5009d53): changes with the same aggregate sign are not freely permutable. Each residue lane now has its own sign lock.
- [Atomic Ferrers port transport](https://github.com/eliottcassidy2000/math/commit/efd4bf428bffa221f0940dfe939598a607691412): independent marked gap components multiply; the exact prefix formula multiplies the nonconstant path quotient counts, not the unconstrained edge alphabet.
