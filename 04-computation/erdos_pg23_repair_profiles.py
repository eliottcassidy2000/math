#!/usr/bin/env python3
"""Generate all line profiles surviving the integer triangle-inequality filter."""
import itertools,sys
R=int(sys.argv[1]) if len(sys.argv)>1 else 20
types=[(2,4,4,1,1),(3,1,8,2,2),(3,0,12,3,1),(4,1,0,0,0),(4,0,4,1,1)]
pts=[v for v in itertools.product(range(3),repeat=3) if next((x for x in v if x),0)==1]
lines=[[i for i,v in enumerate(pts) if sum(a*b for a,b in zip(l,v))%3==0] for l in pts]
surv=[]
def visit(x,D):
 if len(x)<5:
  d=types[len(x)][0]
  for a in range((R-D)//d+1):
   visit(x+[a],D+a*d)
  return
 h=sum(x)
 C=max(0,(3*D-2*R+1)//2)
 if C>h*(h-1)//2:return
 U=3*(9*(13-h)+sum(a*t[1] for a,t in zip(x,types)))
 B=sum(a*t[2] for a,t in zip(x,types))
 pairs=[]
 for i in range(5):
  for j in range(i,5):
   n=x[i]*(x[i]-1)//2 if i==j else x[i]*x[j]
   gain=2*types[i][3]*types[j][3]
   B+=n*gain
   pairs.append((gain-2*types[i][4]*types[j][4],n))
 for loss,n in sorted(pairs):
  a=min(C,n)
  C-=a
  B-=a*loss
 W=U+B-8*(R-D)
 if not (U>B and W>0 and W*W>4*U*B):
  surv.append(x+[D])
visit([],0)
print(len(surv),*sum((list(p) for p in pts),[]),*sum(lines,[]),*sum(surv,[]))
