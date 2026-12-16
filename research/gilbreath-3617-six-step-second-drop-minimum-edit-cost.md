# The second six-step saving is not a small edit

At the 3617 synthetic wheel, compare the usual 2k-tile repair B_k (type 5 at x and type 1 at x+9 for each named deleted site x) with an optimal 2k−1 repair Z. When the saving first becomes possible at k=152, the minimum edit is **remove 68, insert 67**. At k=153 it is **remove 67, insert 66**. The measures are directed: we minimize |Z minus B_k|; the number removed is necessarily one larger. This compares with the [small three-for-two moves at 181 and 223](https://github.com/eliottcassidy2000/math/blob/5edf46c5cae7be5cf5a37accb3a565cac8ec399b/research/gilbreath-3617-six-step-rail-181-223-exact-three-for-two.md), not just the unrestricted tariff.

Use the [exact parity-slot CNF](https://github.com/eliottcassidy2000/math/blob/462e17865d696e51c7a5cfd86c56a38dd8dba959/research/gilbreath-3617-six-step-rail-complete-second-threshold-152.md). Every possible candidate is already an optimal-size repair, and every optimal-size repair is represented. Add one cardinality bound on the variables for tiles outside B_k. Native Z3 found no witness when it was limited to 66 new tiles at k=152 or 65 at k=153. At the next value, the tapes below are explicit witnesses, each checked independently against all named cells. Thus the first saved tile requires a collective change, even though a widely separated rail length admits a small correction.

Save the linked tariff replay as `rail.py`. The following checks the witnesses and the two infeasible budgets. It returns an error on timeout, not a claimed exclusion.

```python
from rail import instance,verify,cfg,mk,dd,ev,dc
TAPE={
 152:"551535155515355535151535553555553555553535353535553535555535553555360515051505151515050515151515151515151515151515151515151515151515151515151515151515151515151515151515151515151515151515151515151515151515151515151515151515151515151515151555355555555535353555353555555535553555355535355505550555050505553",
 153:"35153555151555151535351535351535355555355555553515313515553535353505113515150515060515150515151515151515151515151515151515151515151515151515151515151415151515151515151515151515151515151515151515151515151515151515151515151515151515151516451555551535555535555535553515355505553535555555160505155505355605161",
}
for k,new in [(152,67),(153,66)]:
 R,V,C=instance(k)
 B={(5,x) for x in R}|{(1,(x+9)%452) for x in R}
 tape=TAPE[k]
 assert len(tape)==2*k-1
 Z=set(verify(k,R,V,{1+7*g+int(a) for g,a in enumerate(tape)}))
 assert len(Z-B)==new and len(B-Z)==new+1
 fmt=lambda x:f"x{x}" if x>0 else f"(not x{-x})"
 C=["(assert "+("(or "+" ".join(map(fmt,c))+")" if c else "false")+")" for c in C]
 D=["(set-option :timeout 90000)","(set-logic QF_FD)"]
 D += [f"(declare-const x{i} Bool)" for i in range(1,len(V)+1)]
 U=" ".join(f"x{i}" for t,i in V.items() if t not in B)
 D+=C+[f"(assert ((_ at-most {new-1}) {U}))","(check-sat)"]
 config=cfg()
 ctx=mk(config)
 dd(config)
 try: assert ev(ctx,"\n".join(D).encode()).decode().strip()=="unsat"
 finally:dc(ctx)
```

As with the tariff itself, this is an exact local finite result, not a consecutive-prime claim.
