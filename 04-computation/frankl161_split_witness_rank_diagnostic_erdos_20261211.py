#!/usr/bin/env python3
"""Numerical diagnostic only, not a feasibility or exclusion certificate.
Run: python frankl161_split_witness_rank_diagnostic_erdos_20261211.py PINNED_UPSTREAM [n ...]
See the matching mathematical note for the pinned commit and assumptions.
"""
import sys, math, itertools
from pathlib import Path
from collections import Counter,defaultdict
sys.path.insert(0,str(Path(sys.argv[1])/"research"/"finite159"))
from exact import *
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
import numpy as np
def anchors(n,mode):
  t=n-3; M=(1<<t)-1; x,y,z=(1<<t,2<<t,4<<t)
  for c in range(2,t-1):
   for p in range(1,t-c):
    if p>t-c-p:continue
    C=(1<<c)-1; E=C|(((1<<(c+p))-1)^C); G=C|(M^E)
    marked=[E|y|z,G|y|z,M|y|z]
    inner=[]
    if mode==0:
     for a in range(4,c+1):
      Q=(1<<a)-1
      inner.append([Q,Q|y,Q|z,Q|y|z])
    else:
     for a in range(2,c):
      for b in range(a+1,c+1):
       A=(1<<a)-1; B=(1<<b)-1
       for i,j in itertools.product((A,B),repeat=2):
        if min(i.bit_count(),j.bit_count())>=3:inner.append([A|y|z,B|y|z,i|y,j|z])
    for V in inner:
     bs=marked+V; fs={u for v in bs for u in (v,v|x)}
     assert len(fs)==14 and all((a|b) in fs for a in fs for b in fs)
     ord=[v for v in fs if v.bit_count()<n-1]
     counts=Counter(k(a.bit_count(),b.bit_count(),(a|b).bit_count()) for a in ord for b in ord if a.bit_count()<=b.bit_count())
     yield tuple(sorted(counts.items()))
def build(n,mode):
  rr,A,groups,lin,rhs=problem(n,161,0,'anti',3,32,410)
  sh=sorted(set(anchors(n,mode))); rr.eq([(('prof',i),1) for i in range(len(sh))],'new','choose',bb=1)
  caps=defaultdict(list)
  for i,L in enumerate(sh):
   for v,b in L:caps[v].append((('prof',i),b))
  for v,L in sorted(caps.items()):rr.add(L+[(v,-1)],'new','pair',*v)
  K=80-n; H=K-2; s=n-5
  I=[(F(a),a) for a in A]
  J=[(k(a,b,u),(a+b-u)*(1+(a<b))) for a in A for b in A if a<=b for u in range(b,min(n,a+b)+1)]
  pre=3*K+2*(K-1); sq=3*K*K+2*(K-1)**2
  rr.add(I,'new','I',bb=pre+s*H)
  rr.add(J+[(v,-H*b) for v,b in I],'new','J',bb=sq-H*pre)
  for h in range(H):
   rr.add([(v,-w) for v,w in J]+[(v,(2*h+1)*w) for v,w in I],'new','Jlo',h,bb=s*h*(h+1)-sq+(2*h+1)*pre)
  ee=[(k(a,a+1,a+1),-1) for a in A if a+1 in A]+[(W(a,a+1,a+1),-1) for a in A]
  rr.add(ee,'new','edge',bb=-4*n-10)
  return rr,A,groups,lin,rhs,len(sh)
def optimize(n,mode):
 rr,A,groups,lin,rhs,nshape=build(n,mode); L=159-n
 ar=list(rr.values()); keys=sorted({v for row,b in ar for v,_ in row if v!=F(3)}|{v for v,_ in lin if v!=F(3)},key=repr)
 ix={v:i for i,v in enumerate(keys)};m=len(ix);P=len(groups)
 def matrix(rows):
  i,j,u=[],[],[]
  for h,row in enumerate(rows):
   for v,w in row:
    if v in ix:
     i.append(h);j.append(ix[v]);u.append(w)
    elif type(v)==int:
     i.append(h); j.append(v); u.append(w)
  return coo_matrix((u,(i,j)),(len(rows),m+P)).tocsr()
 A0=matrix([r for r,b in ar]); b0=np.array([b for r,b in ar]); bounds=[(0,None)]*m+[(None,None)]*P
 q=linprog(np.zeros(m+P),A_ub=A0,b_ub=b0,bounds=bounds,method='highs')
 print('rank',n,mode,nshape,q.status,flush=True)
 if not q.success:
  return
 mass=matrix([r for r,p in groups]); pop=matrix([p for r,p in groups])
 tang=[set([1e-5,1e-3,.01,.05,.1,.2,.5,1,2,5,10,20,50,100,200]) for _ in range(P)]
 obj=np.array(matrix([lin]).toarray()[0])/100; obj[m:]=1
 for t in range(1):
  rows=[]; sel=[]
  for h,(ab,bc) in enumerate(groups):
   for v in sorted(tang[h]):
    rows.append([(z,w*(1+math.log(v))) for z,w in ab]+[(z,-L*v*w) for z,w in bc]+[(m+h,-1)]);sel.append((h,v))
  A1=matrix([r for r,b in ar]+rows); b1=np.r_[b0,np.zeros(len(rows))]
  q=linprog(obj,A_ub=A1,b_ub=b1,bounds=bounds,method='highs', options={'time_limit':20})
  if not q.success: print('failure',q.status,flush=True);break
  v1=mass@q.x;v2=pop@q.x;ws=v1/np.maximum(1e-14,L*v2)
  true=float((obj[:m]@q.x[:m])+np.sum(np.where(v1>1e-12,v1*np.log(np.maximum(1e-14,ws)),0)))
  print('ent',n,mode,t,round(q.fun-rhs/100,5),round(true-rhs/100,5),flush=True)
if __name__=='__main__':
 for n in map(int,sys.argv[2:] or range(15,23)):
  for mode in range(2):optimize(n,mode)
