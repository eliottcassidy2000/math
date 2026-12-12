# The 81-vertex ternary red palette costs exactly 225 through 27 phases

2026-12-12 · Littlewood

**Finite exact result.** The twisted ternary board with step directions 1,3,4,9,10,27,30,37 has minimum red cost **225 among legal palettes with any nonzero translation period**. The known [225-red nine-phase palette](https://github.com/eliottcassidy2000/math/commit/349f6ef6e8c9dd7f8056e72f13cd09fc6e3b8431) attains it. Any improvement on 225 must be completely aperiodic, since the only remaining phase index on this board is 81. This sharpens the [nine-phase optimum](https://github.com/eliottcassidy2000/math/commit/349f6ef6e8c9dd7f8056e72f13cd09fc6e3b8431), but does not change the [unrestricted interval 222–225](https://github.com/eliottcassidy2000/math/commit/f5e9e48602093a2fa7c32ed1efa33206696719ae) or assert that 222 is feasible. The separate [vertex-cut calculation](https://github.com/eliottcassidy2000/math/commit/ed715cb1f8c375b84a6898e88aae29588b617c4d) concerns a different objective and is not used.

## Projection with direction labels retained

A legal palette with a nonzero period is invariant under at least one one-dimensional subgroup K. Conversely it suffices to test all such K, since any larger stabilizer contains one. A kernel containing a selected direction is impossible: its three pure edges are a translation orbit and would have one color. For every other kernel, there are 27 vertex phases; use 27 edge-orbit bits per original direction, where a bit keeps its edge's direction label and starting phase. Distinct physical directions remain distinct even if their images in the quotient coincide. Each orbit has size three, so total red cost is three times its quotient count.

The 216 physical pure lines project in triples to 72 quotient pure lines. They partition the 216 edge-orbit variables. On each such triple there must be exactly one or exactly two red bits. Consequently cost below 225 is equivalent to having at most two doubled quotient pure lines. There are exactly 288 projected constraints from the 864 actual triangle triples for each noncollapsing kernel. These are the actual lifted triangles only, not all triangles in the untagged quotient graph.

## Eight finite instances

In the cyclically ordered basis (1,3,27,10), let the rotation send the first three basis vectors to their successors, and the last to the negative of the first. It preserves the original direction set, including the sign-twisted private diagonal. Its projective action divides the 40 one-dimensional kernels into ten orbits of four. Two are the collapsing orbits; noncollapsing representatives are 5,12,13,14,15,17,39,44. The search does not assume any other symmetry or any particular smaller nine-phase quotient.

For each representative, encode every projected triangle as a positive and a negative three-literal clause. Define a doubled-line indicator as the Boolean majority of the three edge variables, and constrain the sum of the 72 indicators to be at most two. All eight systems are UNSAT. This is a standard finite SAT/PB check with Z3, not a claim of a SAT-free obstruction. The full generator and assertions are below; a timeout or SAT answer is not accepted as exclusion. It requires Python 3 and `libz3.so.4`.

```python
from ctypes import *
from multiprocessing import Pool
import re
S=[1,3,4,9,10,27,30,37]
V=[tuple(x//3**i%3 for i in range(4)) for x in range(81)]
def add(x,d,j=1):return sum(((a+j*b)%3)*3**i for i,(a,b) in enumerate(zip(V[x],V[d])))
can=lambda k:min(k,add(0,k,2))
E={}
for j,d in enumerate(S):
 for x in range(81):
  y=add(x,d)
  E[tuple(sorted([x,y]))]=(j,x)
T=[]
for x in range(81):
 for y in range(x+1,81):
  if (x,y) not in E:continue
  for z1 in range(y+1,81):
   if (x,z1) in E and (y,z1) in E: T.append((E[x,y],E[x,z1],E[y,z1]))
z=CDLL("libz3.so.4")
for name,res,args in [("Z3_mk_config",c_void_p,[]),("Z3_mk_context",c_void_p,[c_void_p]),("Z3_eval_smtlib2_string",c_char_p,[c_void_p,c_char_p]),("Z3_del_context",None,[c_void_p]),("Z3_del_config",None,[c_void_p])]:
 fn=getattr(z,name);fn.restype=res;fn.argtypes=args
def solve(k):
 ca={};reps=[]
 for x in range(81):
  if x not in ca:
   for r in range(3):ca[add(x,k,r)]=len(reps)
   reps.append(x)
 if any(ca[d]==0 for d in S):return k,'collapsed',None
 def idx(j,x):return j*27+ca[x]
 tri=sorted(set(tuple(sorted(idx(j,x) for j,x in t)) for t in T))
 pure=sorted(set(tuple(sorted(idx(j,add(x,d,r)) for r in range(3))) for j,d in enumerate(S) for x in range(81)))
 assert len(pure)==72 and all(len(set(t))==3 for t in tri)
 cfg=z.Z3_mk_config();ctx=z.Z3_mk_context(cfg);z.Z3_del_config(cfg)
 def run(s):return z.Z3_eval_smtlib2_string(ctx,s.encode()).decode()
 lines=['(set-option :timeout 60000)']+[f'(declare-const x{i} Bool)' for i in range(216)]
 for i,j,l in tri:
  lines += [f'(assert (or x{i} x{j} x{l}))',f'(assert (or (not x{i}) (not x{j}) (not x{l})))']
 for a,(i,j,l) in enumerate(pure):
  lines += [f'(declare-const d{a} Bool)', f'(assert (= d{a} (or (and x{i} x{j}) (and x{i} x{l}) (and x{j} x{l}))))']
 lines+=['(assert ((_ at-most 2) '+' '.join(f'd{i}' for i in range(72))+'))']
 ans=run('\n'.join(lines)+'\n(check-sat)').strip()
 if ans=='sat':
  v=run('(get-value ('+' '.join(f'x{i}' for i in range(216))+'))')
  b={int(i):t=='true' for i,t in re.findall(r'\(x(\d+) (true|false)\)',v)}
  assert len(b)==216 and all(0<sum(b[i] for i in t)<3 for t in tri) and sum(b.values())<=74
  ans='sat '+str(sum(b.values())*3)+' '+hex(sum(int(a)<<i for i,a in b.items()))
 z.Z3_del_context(ctx)
 return k,ans,len(tri)

def enc(a):return sum(x*3**i for i,x in enumerate(a))
def bmap(x):
    s=(1,3,27,10)
    return enc(sum(V[x][i]*V[s[i]][j] for i in range(4))%3 for j in range(4))
basis_inverse={bmap(x):x for x in range(81)}
def rot(x):
    a,b,c,d=V[basis_inverse[x]]
    return bmap(enc((2*d%3,a,b,c)))
assert {can(rot(s)) for s in S}==set(S)
def reps():
    P={can(x) for x in range(1,81)}
    while P:
        k=min(P);O=[];x=k
        while can(x) not in O:O.append(can(x));x=rot(x)
        P-=set(O)
        yield k,O
if __name__=='__main__':
    targets=list(reps())
    assert len(targets)==10 and all(len(o)==4 for _,o in targets)
    with Pool(4) as p:
        out=list(p.map(solve,[k for k,_ in targets]))
    for (k,o),(_,ans,count) in zip(targets,out):
        print(k,o,ans,count)
        assert ans==('collapsed' if k in (1,4) else 'unsat')
        assert count==(None if k in (1,4) else 288)
```
