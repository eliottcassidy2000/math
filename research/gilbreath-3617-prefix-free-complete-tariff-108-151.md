# Prefix-free stride-six repairs have two earlier breakpoints

Remove the prefix's help entirely from the equal-ratio width-eight 3617 wheel. Fix every reference tile except the k sites of a translated stride-six run, and replace the deleted tiles only with foreign tiles. The exact unrestricted tariff is:

| Deleted sites k | Prefix-free price | Price with the original fixed prefix on the original run |
|---|---:|---:|
| 1–107 | 2k+2 | 2k+1 |
| 108 | 2k+1 | 2k+1 |
| 109–150 | 2k+1 | 2k |
| 151 | 2k | 2k |
| 152–225 | 2k | 2k−1 |

Thus the prefix saves precisely one tile **except at 108 and 151**, where it saves nothing. This extends the [known prefix-free tail from 193](https://github.com/eliottcassidy2000/math/blob/ef84eb295e3ac312134a268e776e6a1113598092/research/gilbreath-3617-prefix-free-translated-six-rail.md) and compares it with the [marked rail](https://github.com/eliottcassidy2000/math/blob/919307fc125bfb8729a2588e76631a26aad407f4/research/gilbreath-3617-six-step-rail-complete-second-saving-152.md).

## The early endpoint resonance

Without the prefix, lanes 0 and 7 demand exactly 2k distinct foreign tiles. All requested sites have the same parity; the displacement difference of those lanes is always odd. Translate the first deleted site to 6, since all incidences translate together in this prefix-free model. At every deleted site x, the standard pair is type 5 at x and type 1 at x+9. The sole missing contacts of that bank before k=109 are lane 7 at the first site and lane 5 at the last. One can always buy both separately (type 1 at 9 and type 6 at 6k−198), so the price is at most 2k+2.

At k=108 a single type-1 tile at coordinate **9** covers both: its lane-7 hit is 6 and its lane-5 hit is 196, the final site 6·108 mod 452. For every later k the standard bank itself covers the last lane-5 site via a wrap from 108 rungs earlier. Thus the same tile at 9 offers the upper bound 2k+1 throughout 108–150.

## Exact replay of the remaining lower bounds and later construction

At budget 2k each charged site chooses exactly one tile. At budget 2k+1, designate one tile for each charged site, and regard the possible remaining tile as a spare. A spare may itself hit a charged site: the formulation does not exclude this. For each uncharged contact require some slot tile or the spare to hit it. There can be at most one spare. Conversely a satisfying assignment realizes the stated upper bound, since a coincident spare can be ignored.

The SAT and SMT tactics agreed that 2k is impossible through 150 and achievable at 151–225. The 2k+1 formula is impossible through 107 (checked by SMT for all, also by SAT at 34–107, with the earlier short-run separation argument available below that). Two separate direct cover checks test the simple upper banks through 150 and every positive 2k witness thereafter. No claim is made about arbitrary nonprogression deletion sets or actual consecutive primes.

```python
from itertools import combinations
from z3 import Bool, Or, Not, AtMost, Tactic, is_true, sat, unsat
N=452
E=sorted([0,18,1,36,2085,19,2055,54],key=lambda x:x%8)
S=[[(E[(j-i+7)%8]-e-E[7-i])//8%N for j,e in enumerate(E)] for i in range(7)]
def hits(U):
    return {(j,(x+d)%N) for i,x in U for j,d in enumerate(S[i])}
def replay(k, spare, tactic, expect):
    R=[6*i%N for i in range(1,k+1)]
    T={(j,x) for x in R for j in range(8)}
    def choices(j,x):return [(i,(x-S[i][j])%N) for i in range(7)]
    D=[choices(j,x) for j,x in sorted(T) if j in (0,7)]
    V={a:Bool('t%d_%d'%a) for g in D for a in g}
    assert len(V)==14*k
    P=sorted((j,x) for j,x in T if j not in (0,7))
    W={a:Bool('e%d_%d'%a) for j,x in P for a in choices(j,x)} if spare else {}
    C=[]
    for g in D:
        z=[V[a] for a in g]; C.append(Or(z))
        C.extend(Or(Not(a),Not(b)) for a,b in combinations(z,2))
    for j,x in P:
        A=choices(j,x)
        C.append(Or([V[a] for a in A if a in V]+[W[a] for a in A if a in W]))
    if spare:C.append(AtMost(*W.values(),1))
    solver=Tactic(tactic).solver();solver.add(C)
    assert solver.check()==(sat if expect else unsat),(k,spare,tactic)
    if expect:
        m=solver.model()
        U={a for D in (V,W) for a,z in D.items() if is_true(m.eval(z,model_completion=True))}
        assert len(U)<=2*k+spare and T<=hits(U)
for k in range(1,226):
    for tactic in ('sat','smt'):
        replay(k,False,tactic,k>=151)
    if k<=108:
        replay(k,True,'smt',k==108)
        if k>=34: replay(k,True,'sat',k==108)
    if k<=150:
        R=[6*i%N for i in range(1,k+1)]
        U={(5,x) for x in R}|{(1,(x+9)%N) for x in R}
        U |= {(1,9),(6,(6*k-198)%N)} if k<108 else {(1,9)}
        assert len(U)==2*k+(2 if k<108 else 1)
        assert {(j,x) for j in range(8) for x in R}<=hits(U)
```
