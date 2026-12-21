# Nine integer leaves exclude rephased 601 and fixed 631

For the finite synthetic row-238 adjacency problem, the *integer* prime cap is at least **607 rephased** and **641 fixed**. Combining with the checked upper witnesses, the respective brackets are **607–683** ([112 paid classes](./heraclitus-gilbreath-row238-integer-rephased-fence-cap683.md)) and **641–733** ([118 paid classes](./gilbreath-row238-fence-cap733-and-global-cardinality-lower99.md)). This does not change the fractional thresholds 599 and 631, or certify simultaneous primality of the marked sites.

The [one-phase 599 proof](./littlewood-gilbreath-row238-fence-cap599-one-phase-cut.md) grows into two small decision trees, both beginning with whether prime 47 uses offset residue 18. Branch positives restrict the prime to this residue; the relaxation can still leave it unused. Branch negatives exclude it. Every integral assignment is in one branch at each split. At a leaf, the verifier computes a maximum weighted cover separately for each prime over its remaining residues, adds four free singleton maxima in the rephased case, and finds that the result is strictly less than the weight of all holes.

| Mode, excluded cap | Leaves | Depth | Smallest exact weight deficit |
| --- | ---: | ---: | ---: |
| Rephased, 601 | 5 | 3 | 166 |
| Fixed, 631 | 4 | 3 | 36 |

In the fixed case, the entire branch rejecting offset 18 at 47 is already impossible without any further choices. The offset is also used in the known rephased upper construction. That agreement suggests a useful branching coordinate, not a theorem that an optimal fence must choose it.

The [certificate JSON](https://github.com/eliottcassidy2000/math/blob/22e4ca3effcfc7bdcf8fca185c3f9f27873a64ba/research/data/littlewood-gilbreath-row238-branch-cuts-601-631.json) includes the finite inputs and leaf weights; they also agree with the inputs in the [original rephased verifier](./euler-gilbreath-row238-variable-intercept-fence-cap691.md). Linear optimization was used only to find weights. The following replay has no numerical solver or tolerances. Offsets and residue choices are integers.

```python
import json
from math import isqrt

def prime(p):
    return p>=2 and all(p%d for d in range(2,isqrt(p)+1))

def verify(Q,base,x,rigid,cap,rephased,T):
    U = [u for u in range(0,4483,2) if u not in Q
         and all((x+u)%p for p in (rigid if rephased else base))]
    assert len(U)==(515 if rephased else 490)
    P = {p for p in range(2,cap+1) if prime(p) and p not in base}
    if rephased:
        P |= {61,71,809}
    allowed = {p:set(range(p)) - {q%p for q in Q} for p in P}

    def walk(t,allowed,trail):
        if 'w' in t:
            W=t['w']
            if isinstance(W,str):
                W=[int(W[j:j+t['step']],36) for j in range(0,len(W),t['step'])]
            assert len(W)==len(U) and min(W)>=0
            C=4*max(W) if rephased else 0
            for p in P:
                a=[0]*p
                for u,w in zip(U,W):
                    a[u%p]+=w
                C+=max((a[r] for r in allowed[p]),default=0)
            assert sum(W)>C,(trail,sum(W),C)
            return [(trail,sum(W),C)]
        p,r=t['p'],t['r']
        assert r in allowed[p]
        return (walk(t['no'],{**allowed,p:allowed[p]-{r}},trail+[(p,r,False)])
                +walk(t['yes'],{**allowed,p:{r}},trail+[(p,r,True)]))
    return walk(T,allowed,[])

D=json.load(open("littlewood-gilbreath-row238-branch-cuts-601-631.json"))
for t in D["cases"]:
    R=verify(set(D["Q"]),set(D["base"]),D["x"],D["rigid"],
             t["cap"],t["rephased"],t["tree"])
    print(t["cap"],len(R),max(len(path) for path,_,_ in R),
          min(s-c for _,s,c in R))
# 601 5 3 166
# 631 4 3 36
```
