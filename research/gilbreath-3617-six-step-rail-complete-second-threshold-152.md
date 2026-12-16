# The six-step repair tariff has a second exact drop at 152

The complete tariff for deleting the first k sites of the stride-six rail in the equal-ratio p=3617 synthetic wheel, keeping the other reference tiles, is:

| Range | Minimum foreign tiles |
|---|---:|
| 1–108 | 2k+1 |
| 109–151 | 2k |
| 152–225 | 2k−1 |

The [first drop and lower bounds](https://github.com/eliottcassidy2000/math/blob/733e5e0e457c47a4b53b4611deeb05d8bc976f2b/research/gilbreath-3617-six-step-rail-price-drop-109.md), [middle cases through 143](https://github.com/eliottcassidy2000/math/blob/3fa0f96cd5f63fcb1a4934d047ec61cd05e64c3b/research/gilbreath-3617-six-step-repair-middle-through-143.md), and [tail from 171](https://github.com/eliottcassidy2000/math/blob/e5c6eda03e623b98a10de5a66fd84a117c7c68fc/research/gilbreath-3617-exact-six-step-repair-171-through-225.md) leave just 144–170. In that interval, the 2k−1 bound is impossible at k=144,…,151 and attainable at every k=152,…,170. This improves the second threshold from the first known endpoint witness at 171, and distinguishes a newly attainable bank from an improvement made by a tiny change to the standard bank.

## Exact reduction and replay

For equality in the parity bound, each required lane-0 address and each required lane-7 address must get its own tile (no tile hits both on even sites). Lane 7 at site 6 is already supplied; every other such slot has exactly seven possible tiles, one for each foreign type. Choose exactly one tile per slot. For each remaining required cell, add one clause listing all these choices that hit it. This gives an equivalence, including the direction that any 2k−1 repair necessarily appears; the equality model has no spare tile. We ran native Z3 on the same clauses via both its default Boolean solver path and its explicitly selected SAT tactic, with identical results. All 19 positive witnesses were checked against the actual named cells from scratch. This is a reproducible finite SAT calculation, not a claim of a human structural proof of the transition or about consecutive primes.

For a solver-free check of the new threshold witness, in site order 6,12,… and slot order 0,7 (skipping lane 7 at site 6), choose these 303 zero-based foreign types:
```text
361605013501350136060606260626060626033336160606060606060606060606060626063606360636060216121612161216121515161216121612111612161213161216121612141612141415141514151415161515151615161516151514151215151215121516151513151515151515151515160616060606160616061605063606060606060606061606060606060606060606060
```

Run with Python and the native Z3 shared library; no Python Z3 dependency is needed. With the code below use `python rail.py 144 170 30000`. It asserts the exact result at each k, checks the printed witness, and checks the coverage of every solver witness. Replacing `(check-sat)` by `(check-sat-using sat)` gives the second run.

```python

from itertools import combinations
E=sorted([0,18,1,36,2085,19,2055,54],key=lambda x:x%8)
N=452
S=[[(E[(j-i+7)%8]-E[j]-E[7-i])//8%N for j in range(8)] for i in range(7)]
F=[[],[367],[307,450,300],[57],[],[],[122,327],[6]]
def instance(k):
 R=[(6*i)%N for i in range(1,k+1)]
 D=[[(i,(x-S[i][j])%N) for i in range(7)] for x in R for j in [0,7] if x not in F[j]]
 V={t:1+7*g+i for g,ts in enumerate(D) for i,t in enumerate(ts)}
 assert len(V)==7*len(D)==7*(2*k-1)
 C=[[V[t] for t in ts] for ts in D]
 C+=[[-V[a],-V[b]] for ts in D for a,b in combinations(ts,2)]
 for x in R:
  for j in range(1,7):
   if x in F[j]:continue
   C.append([V[(i,(x-S[i][j])%N)] for i in range(7) if (i,(x-S[i][j])%N) in V])
 return R,V,C
def verify(k,R,V,ans):
 Z=[t for t,n in V.items() if n in ans]
 assert len(Z)==2*k-1
 H={(j,(z+S[i][j])%N) for i,z in Z for j in range(8)}
 assert all((j,x) in H for x in R for j in range(8) if x not in F[j])
 return Z

import ctypes as ct, ctypes.util, re, json, sys, time
L=ct.CDLL(ctypes.util.find_library('z3'))
P=ct.c_void_p
def hook(s,args,res):
 f=getattr(L,s); f.argtypes=args; f.restype=res; return f
cfg=hook('Z3_mk_config',[],P)
mk=hook('Z3_mk_context',[P],P)
ev=hook('Z3_eval_smtlib2_string',[P,ct.c_char_p],ct.c_char_p)
dc=hook('Z3_del_context',[P],None)
dd=hook('Z3_del_config',[P],None)
def solve(k,ms):
 R,V,C=instance(k); n=len(V)
 names={i:f"x{i}" for i in range(1,n+1)}
 fmt=lambda x:names[x] if x>0 else f"(not {names[-x]})"
 args=[f'(set-option :timeout {ms})','(set-logic QF_UF)']+[f'(declare-const x{i} Bool)' for i in range(1,n+1)]
 for cl in C:
  args.append('(assert '+('(or '+' '.join(map(fmt,cl))+')' if len(cl)>1 else fmt(cl[0]) if cl else 'false')+')')
 cfgp=cfg(); ctx=mk(cfgp); dd(cfgp)
 try:
  r=ev(ctx,('\n'.join(args+['(check-sat)'])).encode()).decode().strip()
  if r=='sat':
   model=ev(ctx,('(get-value ('+' '.join(names.values())+'))').encode()).decode()
   passed={int(x) for x in re.findall(r'x([0-9]+) true',model)}
   Z=verify(k,R,V,passed)
   assert len(Z)==2*k-1
  assert r == ('unsat' if k<=151 else 'sat'), (k,r)
  return k,r
 finally:dc(ctx)
if __name__=='__main__':
 lo,hi,ms=map(int,sys.argv[1:4])
 R,V,C=instance(152)
 bits="361605013501350136060606260626060626033336160606060606060606060606060626063606360636060216121612161216121515161216121612111612161213161216121612141612141415141514151415161515151615161516151514151215151215121516151513151515151515151515160616060606160616061605063606060606060606061606060606060606060606060"
 assert len(bits)==303
 verify(152,R,V,{1+7*g+int(a) for g,a in enumerate(bits)})
 from concurrent.futures import ProcessPoolExecutor,as_completed
 with ProcessPoolExecutor(max_workers=4) as ex:
  jobs=[ex.submit(solve,k,ms) for k in range(lo,hi+1)]
  for j in as_completed(jobs): print(*j.result(),flush=True)

```
