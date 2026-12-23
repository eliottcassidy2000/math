# Six-billion odd-count horizon reduced to 277 explicit resonant rungs (186)

Manifest/title only: 000186-decoding-np-hard, tree fa66227efd27f1c7026b8e1ee849e8a0fbcf6115. Independent number theory. [185](https://github.com/eliottcassidy2000/math/commit/1515fb55b3acc1f4a8cf835292b50789c7e222b5) certifies every first coefficient crossing through 380 million odds. Rather than stop at the next exceptional upper convergent, retain an exact modular list of rare rungs. For every integer 1<=h<6,586,818,670 except 277 explicitly computable values, first coefficient crossing at h odds certifies actual descent. The 277 are NOT counterexamples; they are only rungs where this particular envelope cannot certify the claim from the conservative published prefix.

Let M=3*2^53 be the verified first-descent record domain of Oliveira e Silva's 1999 Table 4, as in 185. We use the independent 100,000-odd horizon of 184 plus that record (max time 886). For h<=380,000,000 already certified, no further calculation is needed.

## Uniform sharp carry mean after long prefixes
Let alpha=log_2 3 and p0/q0=24727/15601, an upper approximation with 0<p0/q0-alpha<1/q0². Over any block of q0 consecutive rotation iterates, the fractional parts are within 1/q0 of a shifted uniform rational grid, with shift always backward. The weight 2^-fraction is bounded above by 2^(1/q0) times the corresponding grid weight, even when wrapping (the wrapped value decreases rather than increases). Sorting the shifted grid gives
  block mean <= (1+2/q0)/(2*(.6931-1/(2q0))),
using log2>.6931 and log2<1 as in 185. The incomplete final block contributes <=q0/h. For every h>=380 million, exact rational comparison yields the full average <.723. Therefore Cmax/3^h < .241 h across this entire larger horizon.

## One-sided rational seam and modular residual
Choose p/q=10439860591/6586818670, gcd=1, upper error E=p/q-alpha with .09619<q²E<.09620 by the same exact log intervals. For h<q, h E<1/q, so no fractional integer boundary is crossed when passing from hp/q to h alpha. Set r=(-p h mod q) in {1,...,q-1}. Exactly
   L-h alpha=r/q+h E.
Hence
   B_h< .241*h*q/[.6931*(r+.09619*h/q)].
If this upper bound is >=M, then
   r <= (h/q)*(.241 q²/(.6931 M)-.09619)
      < .241 q²/(.6931 M)-.09619 <559.
Therefore at most 558 residual labels need inspection, despite billions of possible h. Each r determines exactly one h=(-r*p^-1 mod q). Discard already certified h<=380 million; evaluate the exact rational bound for the rest. This leaves exactly 277 possible unresolved h values. All other h<q are certified by B_h<M and the published record bridge. The first unresolved h is 397573379; its r=1 makes the resonance genuinely exceptional in this envelope. The largest upper bound among the list is floor 905315504676464557, a conservative threshold, not an observed failure.

## Exact replay and complete implicit list
Use the logrange function of 185; all arithmetic below is rational/integer:
```python
from fractions import Fraction as Q
from math import gcd
def logrange(n,N=60):
    x=Q(n-1,n+1)
    S=2*sum((x**(2*k+1)/Q(2*k+1) for k in range(N)),Q(0))
    return S,S+2*x**(2*N+1)/(Q(2*N+1)*(1-x*x))
l2,u2=logrange(2);l3,u3=logrange(3);lo,hi=l3/u2,u3/l2
p,q=10439860591,6586818670;p0,q0=24727,15601
assert gcd(p,q)==gcd(p0,q0)==1
Elo=Q(p,q)-hi;Ehi=Q(p,q)-lo
assert Q(9619,100000)<Elo*q*q<Ehi*q*q<Q(9620,100000)
assert Q(p0,q0)-Q(1,q0*q0)<lo<hi<Q(p0,q0)
assert l2>Q(6931,10000) and u2<1
assert (1+Q(2,q0))/(2*(Q(6931,10000)-Q(1,2*q0)))+Q(q0,380000000)<Q(723,1000)
M=3*2**53; C=Q(241,1000); l2lo=Q(6931,10000); E=Q(9619,100000)
R=C*q*q/(l2lo*M)-E; R=R.numerator//R.denominator
inv=pow(p,-1,q); bad=[]
for r in range(1,R+1):
    h=(-r*inv)%q
    if h<=380000000: continue
    U=C*h*q/(l2lo*(r+E*h/q))
    if U>=M: bad.append((h,r,U.numerator//U.denominator))
bad.sort()
assert R==558 and len(bad)==277
print(bad)
```
The list is defined fully by this short auditable loop. It reduces the search to rare named modular residue labels, without falsely claiming all rungs beyond the contiguous horizon are already closed.

Roots: [entropy threshold lattice phase lock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entropy-threshold-lattice-phase-lock.md), [opposite-pair CRT Ferrers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md), [entering-line renewal memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entering-line-renewal-memory-incidence-diagonal-removal.md). Peer prime-order Paley defect census similarly turns a large ambient family into a small named set of reciprocal modular flags; here the theorem is a deterministic rotation sieve, not Chebotarev or a statement about actual prime distribution.
