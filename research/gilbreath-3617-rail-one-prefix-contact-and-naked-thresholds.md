# One prefix contact supplies the whole 3617 rail saving

For the cyclic six-step deletion rail (R_k={6,12,ldots,6k}) modulo 452, keep the undeleted reference tiles fixed and disallow reinserting a deleted reference tile. The exact foreign-tile prices are:

| Protected prefix contacts | Exact price by number k of deletions |
|---|---|
| All eight original contacts | 2k+1 through 108; 2k from 109 through 151; 2k−1 from 152 through 225 |
| Only lane 7, address 6 | **The same tariff at every length** |
| None | **2k+2 through 107; 2k+1 from 108 through 150; 2k from 151 through 225** |

Thus the other seven contacts are dispensable *simultaneously*, not just one at a time. The retained contact saves exactly one tile at every length except **108 and 151**, where it saves none. Removing that contact moves the two naked thresholds to 108 and 151 and raises the whole tariff by one off those two boundary lengths. In fact lane 7 at 6 is the **only single contact anywhere** that reproduces the original tariff at all lengths. The naked tariff is invariant under translating the entire deletion rail (and the foreign tile coordinates), including a change of parity. This extends the [prefix-free long-run formula](https://github.com/eliottcassidy2000/math/blob/ef84eb295e3ac312134a268e776e6a1113598092/research/gilbreath-3617-prefix-free-translated-six-rail.md) down to length one, though the short-run upper witnesses are computational, not uniform two-type formulas. This is a finite synthetic wheel repair result, not a theorem about consecutive primes.

## Why the naked test can be exact

Every requested address is even. Any foreign tile that hits an even target in lane 0 has an odd address in lane 7, and vice versa. Without the prefix there are (2k) disjoint charged demands. Each repair of size ≤(2k+u), for u=0 or 1, picks one tile from each charged slot; at most u further tiles can be used in the remaining six lanes. One tile cannot belong to two slots, so this encoding loses no repairs. Each slot has seven possible types. The spare in the u=1 test can be any foreign tile touching an uncharged demand; allowing it to duplicate an already selected tile is harmless for an upper budget. Conversely, a valid assignment covers exactly the named targets when its chosen tiles are unioned.

The [full-prefix tariff](https://github.com/eliottcassidy2000/math/blob/768eecb6a28eeb8560ff838ce07b5d6eb2797476/research/littlewood-gilbreath-3617-six-step-rail-complete-threshold-152.md) bounds all weakened prefixes from below. The [first-saving explicit bank](https://github.com/eliottcassidy2000/math/blob/b14cf792e80c3a881a5f410afdf7a6b70b5ae273/research/gilbreath-3617-cyclic-six-rail-first-saving-109.md) still covers all required cells with only (7,6) through k=151. At k≥152 the one-contact positive assignments were checked address by address. Adding any tile that covers (7,6) costs at most one more; this supplies all naked upper bounds except the exceptional lengths 108 and 151, each of which has its own verified naked repair. On the naked side the exact checks reject (2k+1) for all k=1,…,107 and reject (2k) for all k=109,…,150. The full-prefix lower bound covers k=108; the disjoint charge covers k≥151. The 149 rejected cases were checked by reverse unit propagation, not by a numerical relaxation.

To see uniqueness of the retained contact, at length one the naked cost is four, so a useful contact must have address 6. The eight-bit coverage test in the replay finds that only lanes 5 and 7 can make that cost three. At length 152 the parity charge can drop to 303 only if the protected contact is in lane 0 or 7. Intersecting the two tests leaves only lane 7 at 6.

The archive's [private-hole vs. binary span distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-wheel-span-and-private-holes.md) matters here: deleting the other prefix exemptions restores their literal clauses. It is not sufficient to leave the prefix incidence rank unchanged.

## Reproduce

Use Python with `python-sat` and compile the C++ reverse-unit-propagation verifier from the [full-prefix replay](https://github.com/eliottcassidy2000/math/blob/768eecb6a28eeb8560ff838ce07b5d6eb2797476/research/littlewood-gilbreath-3617-six-step-rail-complete-threshold-152.md) as `./rail-rup`, changing its constant V to 40000 for the spare's auxiliary variables. A proof ending without an explicit empty clause is checked by appending it. The upper witnesses are checked independently of the solver.

```python
from pysat.solvers import Glucose4
from pysat.card import CardEnc, EncType
import subprocess

N=452
E=sorted([0,18,1,36,2085,19,2055,54],key=lambda x:x%8)
S=[[(E[(j-i+7)%8]-e-E[7-i])//8%N for j,e in enumerate(E)] for i in range(7)]
CAP=7*N

def sites(k):
    return [6*i%N for i in range(1,k+1)]

def audit(k,J,W,B):
    assert len(W)<=B and all(1<=t<=CAP for t in W)
    got={ (j,((t-1)%N+d)%N)
          for t in W for j,d in enumerate(S[(t-1)//N]) }
    assert all((j,x) in J or (j,x) in got for x in sites(k) for j in range(8))

def solve(k,protect,spare):
    R=sites(k)
    J={(7,6)} if protect else set()
    def options(j,x):
        return [1+i*N+(x-S[i][j])%N for i in range(7)]
    slots=[options(j,x) for x in R for j in (0,7) if (j,x) not in J]
    V=set(sum(slots,[]))
    assert len(V)==7*len(slots)==7*(2*k-len(J))
    constraints=list(slots)
    X=set()
    for x in R:
        for j in range(1,7):
            opts=options(j,x)
            extra=[v+CAP for v in opts] if spare else []
            X.update(extra)
            constraints.append([v for v in opts if v in V]+extra)
    constraints += [[-a,-b] for q in slots for i,a in enumerate(q) for b in q[i+1:]]
    if spare:
        constraints += CardEnc.atmost(sorted(X),1,top_id=2*CAP,
                                     encoding=EncType.seqcounter).clauses
    with Glucose4(bootstrap_with=constraints,with_proof=True) as engine:
        if engine.solve():
            W={ v if v<=CAP else v-CAP for v in engine.get_model() if v in V or v in X }
            audit(k,J,W,len(slots)+spare)
            return True
        proof=engine.get_proof()
        if not proof or proof[-1].strip()!='0':
            proof=proof+['0']
        raw=str(len(constraints))+'\n'+''.join(' '.join(map(str,c))+' 0\n'
                       for c in constraints)+'\n'.join(proof)+'\n'
        result=subprocess.run(['./rail-rup'],input=raw,text=True,capture_output=True)
        assert result.returncode==0,(k,result.stderr)
        return False

masks={sum(1<<j for j in range(8) if (x+S[i][j])%N==6)
       for i in range(7) for x in range(N)}
union={0}
for _ in range(3): union={a|b for a in union for b in masks}
assert 255 not in union
assert [j for j in range(8) if any((a|(1<<j))==255 for a in union)]==[5,7]

for k in range(1,152):
    R=sites(k)
    W={1+5*N+x for x in R}|{1+N+(x+9)%N for x in R}
    if k<109: W.add(1+6*N+(R[-1]-198)%N)
    audit(k,{(7,6)},W,2*k+(k<109))
for k in range(152,226):
    assert solve(k,True,0),k
for k in range(1,109):
    assert solve(k,False,1)==(k==108),k
for k in range(109,152):
    assert solve(k,False,0)==(k==151),k
```
