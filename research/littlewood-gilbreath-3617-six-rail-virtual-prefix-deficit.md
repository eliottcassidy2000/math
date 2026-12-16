# Free-contact deficit of the six-step repair rail at 3617

The [ordinary cyclic six-step tariff](https://github.com/eliottcassidy2000/math/blob/768eecb6a28eeb8560ff838ce07b5d6eb2797476/research/littlewood-gilbreath-3617-six-step-rail-complete-threshold-152.md) allows the actual prefix contacts. The [one-contact and prefix-free result](https://github.com/eliottcassidy2000/math/blob/4b09c7edf74ecf168b3746bd69bd55ff9480cdb5/research/gilbreath-3617-rail-one-prefix-contact-and-naked-thresholds.md) already shows that the actual lane-7 contact at address 6 does all the work among the existing contacts. Here we locate the next movable contact, which is **not** present in that prefix.

Keep lane 7 at address 6 covered for free, and otherwise discard all prefix contacts. Impose exactly the parity lower budget of **2k−1 foreign tiles**. The least number of additional free contacts, allowed only on the *uncharged* lanes 1 through 6, is:

| k | Minimum additional contacts |
|---|---:|
| 1–108 | 3 |
| 109–118 | 2 |
| 119–151 | 1 |
| 152–225 | 0 |

At the first one-contact length **119**, there are exactly two ways to place that contact: **lane 6 at address 6 or 262**, at rungs 1 and 119 respectively. Keeping all the other real prefix contacts cannot move the one-contact breakpoint earlier or add a third eligible address at 119. This is a perturbation test on the synthetic incidence model, not a claim that these extra cells arise on a legal physical prefix or in a prime string.

## Exact encoding

Use the existing parity bound: every foreign tile meets at most one charged cell in lanes 0 and 7, and the real lane-7 contact at 6 removes one demand. A repair of size 2k−1 must choose exactly one of seven tiles for each remaining charged cell. On every uncharged target add one private Boolean switch that waives only that named clause. A cardinality bound on the switches is the number of additional free contacts offered; real contacts, when retained, are assigned true before the cardinality bound. One solver generates a repair, independently verified by listing its actual contacts. For each plateau's lower bound the solver produces a proof checked by unit propagation. The complete cutoff at 119 is independently tested with all switches except each prescribed candidate disabled, and by a third run allowing every switch *except* those two.

Use the C++ unit-propagation checker from the [complete tariff proof](https://github.com/eliottcassidy2000/math/blob/768eecb6a28eeb8560ff838ce07b5d6eb2797476/research/littlewood-gilbreath-3617-six-step-rail-complete-threshold-152.md), changing `constexpr int V=7*452;` to `constexpr int V=20000;` to allow the switch and cardinality variables. Run the following with python-sat and that compiled checker in the working directory. Keeping a switch on an actual coordinate, rather than granting a generic discount, is what distinguishes the two end addresses at length 119.

```python
import json,sys,subprocess
from pysat.solvers import Glucose4
N=452; E=sorted([0,18,1,36,2085,19,2055,54],key=lambda a:a%8)
S=[[(E[(j-i+7)%8]-e-E[7-i])//8%N for j,e in enumerate(E)] for i in range(7)]
F0={(2,450),(2,300),(6,122)}
MAX=7*N+1
def build(k, old=True, gates=None):
 R=[6*x%N for x in range(1,k+1)]
 skip={(7,6)} if old else set()
 slots=[[1+i*N+(x-S[i][j])%N for i in range(7)] for x in R for j in (0,7) if (j,x) not in skip]
 V=set(sum(slots,[])); assert len(V)==7*(2*k-int(old))
 targets=[(j,x) for x in R for j in range(1,7)]
 cov={(j,x):sorted(V&{1+i*N+(x-S[i][j])%N for i in range(7)}) for j,x in targets}
 core=slots+[[-a,-b] for g in slots for i,a in enumerate(g) for b in g[i+1:]]
 G=set(gates) if gates is not None else (F0 & set(targets))
 aux={c:MAX+i for i,c in enumerate(sorted(G))}
 C=core+[cov[c]+([aux[c]] if c in aux else []) for c in targets]
 return R,V,cov,aux,C
def check(k,slotmask,model):
 R,V,cov,G,C=slotmask
 W={v for v in model if v in V}; assert len(W)==2*k-1
 hits={(j,(v%N+S[v//N][j])%N) for t in W for v in [t-1] for j in range(8)}
 return set(c for c in cov if c not in hits)

from pysat.card import CardEnc
def instance(k, b, fixed=frozenset(), excluded=frozenset()):
    T={(j,6*r%452) for j in range(1,7) for r in range(1,k+1)}
    B=build(k,gates=T); A=B[3]
    C=B[4]+[[A[c]] for c in fixed if c in A]+[[-A[c]] for c in excluded if c in A]
    aux=[v for c,v in A.items() if c not in fixed and c not in excluded]
    return B,C+CardEnc.atmost(aux,bound=b,top_id=max(A.values()),encoding=1).clauses
def audit(k,b,expected,fixed=frozenset(),excluded=frozenset()):
    B,C=instance(k,b,fixed,excluded)
    with Glucose4(bootstrap_with=C,with_proof=not expected) as s:
        assert s.solve()==expected
        if expected:
            extra=check(k,B,s.get_model())-set(fixed)
            assert len(extra)<=b and not (extra & set(excluded))
            return extra
        if [] in C:return
        proof=s.get_proof() or []
        if not proof or proof[-1].strip()!="0":proof.append("0")
        inp=str(len(C))+"\n"+"".join(" ".join(map(str,c))+" 0\n" for c in C)+"\n".join(proof)+"\n"
        res=subprocess.run(["./rail-rup"],input=inp,text=True,capture_output=True)
        assert res.returncode==0,(k,b,res.stderr)
for k in range(1,226):
    b=3 if k<=108 else 2 if k<=118 else 1 if k<=151 else 0
    audit(k,b,True)
    if b:audit(k,b-1,False)
for k in range(1,119):audit(k,1,False,F0)
W={(6,6),(6,262)}
for fixed in (set(),F0):
    for c in W:
        T={(j,6*r%452) for j in range(1,7) for r in range(1,120)}
        assert audit(119,1,True,fixed,T-{c}-fixed)=={c}
    audit(119,1,False,fixed,W)

```
