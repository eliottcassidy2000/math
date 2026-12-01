"""Compute all linear digit-moment equations for lifting the C5 mod-6 certificate."""
from itertools import combinations
import sys, json
R=[4,5,6,0,7,8,1,9,2,3]
S=[list(map(int,z)) for z in "0334420253 0153004355 0223501404 0301130313 0145012424 0241220321 0553144325 0441102215 0354040045 0013545350".split()]
V=list(combinations(range(5),2))
G=[36,37,0,10,9,0]
defects={}
for i,j in combinations(range(10),2):
 if set(V[i]).intersection(V[j]) and (i,j) not in defects:
  k=len(set(abs(v[0]) for v in defects.values()))
  for _ in range(5):
   defects[i,j]=(k+1,G[k]);defects[j,i]=(-k-1,-G[k]);i,j=R[i],R[j]
def old(i,j):
 D=[defects[i,j][1]] if (i,j) in defects else []
 return D+[defects[i,k][1]+defects[k,j][1] for k in range(10) if (i,k) in defects and (k,j) in defects]
def term(i,j):
 return [(i,j)]+([(R[i],R[j])]+[(R[R[i]],R[R[j]])]+[(R[R[R[i]]],R[R[R[j]]])]+[(R[R[R[R[i]]]],R[R[R[R[j]]]])])
rows=[]; labels=[]; odd_slots=[]; seen=set()
for u,v in combinations(range(10),2):
 if (u,v) in seen: continue
 orb=term(u,v)
 for i,j in orb:seen.add(tuple(sorted((i,j))))
 Q=[3]*18
 for d in old(u,v):Q[d%18]-=1
 for r in range(6):
  A=[0]*91
  A[-1]=sum(t*Q[r+6*t] for t in range(3))
  seen_count=0
  slots=[]
  for s,w in enumerate(S):
   for i,j in orb:
    delta=w[j]-w[i]
    if delta%6==r:
     seen_count+=1
     if i:A[s*9+i-1]-=1
     if j:A[s*9+j-1]+=1
     A[-1]-=(delta-r)//6
     slots.append((s,i,j,(delta-r)//6))
  if seen_count!=sum(Q[r::6]):raise ValueError('not mod 6 feasible')
  rows.append([a%3 for a in A]); labels.append((u,v,r));odd_slots.append((Q[r::6],slots))
n=0; piv=[]
for j in range(90):
 t=next((i for i in range(n,len(rows)) if rows[i][j]),None)
 if t is None:continue
 rows[n],rows[t]=rows[t],rows[n];rows[n]=[(x*rows[n][j])%3 for x in rows[n]]
 for i in range(len(rows)):
  if i!=n and (c:=rows[i][j]):rows[i]=[(x-c*y)%3 for x,y in zip(rows[i],rows[n])]
 piv.append(j);n+=1
print('rank',n,'nullity',90-n,'consistent',all(not r[-1] for r in rows[n:]))
if len(sys.argv)>1:
 with open(sys.argv[1],"w") as out:json.dump({"pivots":piv,"rref":rows,"remaining":odd_slots},out)
