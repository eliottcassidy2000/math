from collections import Counter
from itertools import combinations
N=6
edges=list(combinations(range(N),2))
edge={p:1<<i for i,p in enumerate(edges)}
cuts=[]
for s in range(32):
 t=s<<1
 cuts.append(sum(edge[i,j] for i,j in edges if ((t>>i)^(t>>j))&1))
assert len(set(cuts))==32

def paths(m):
 out=[0]*N
 for i,j in edges:
  if m&edge[i,j]: out[i]|=1<<j
  else: out[j]|=1<<i
 d=[[0]*N for _ in range(1<<N)]
 for i in range(N): d[1<<i][i]=1
 for s in range(1,1<<N):
  for i,v in enumerate(d[s]):
   if not v: continue
   a=out[i]&~s
   while a:
    b=a&-a;a^=b
    d[s|b][b.bit_length()-1]+=v
 return sum(d[-1])
even=[c for i,c in enumerate(cuts) if i.bit_count()%2==0]
odd=[c for i,c in enumerate(cuts) if i.bit_count()%2==1]
from itertools import permutations
def perm_mask(m,p):
 ans=0
 for i,j in edges:
  u,v=p[i],p[j]
  bit=bool(m&edge[min(u,v),max(u,v)])^(u>v)
  if bit: ans|=edge[i,j]
 return ans
def normalize(m):
 return m^cuts[m&31]
def check_orbits():
 P=list(permutations(range(6)))
 seen=set()
 expected=[(0,120),(64,240),(128,360),(320,144),(1280,40),(1312,120)]
 spectrum=set()
 for m,n in expected:
  assert m not in seen
  orbit=set()
  cross=[0,0]
  for p in P:
   b=perm_mask(m,p)
   for sign in (0,1):
    c=b^(32767 if sign else 0)
    k=normalize(c);orbit.add(k)
    if k==m and (c&31).bit_count()%2:cross[sign]+=1
  assert len(orbit)==n and not (seen&orbit) and any(cross)
  seen|=orbit
  l=sorted(paths(m^x) for x in even)
  r=sorted(paths(m^x) for x in odd)
  assert l==r and sum(l)==360
  spectrum.update(l)
  print(m,len(orbit),cross,l)
 assert len(seen)==1024
 assert spectrum=={1,3,5,9,11,13,15,17,19,23,25,27,29,31,33,37,41,43,45}

def check_lift():
 def eps(p):
  return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])
 W=((1,2),(3,4),(1,5),(2,3),(4,5),(3,5),(2,5),(2,4),(1,4),(1,3))
 def bg(a,b):
  i,=set(range(1,6))-set(a)-set(b)
  return eps((0,i,*a,*b))
 base=[]
 for i in range(5):
  base.extend(((i,(i+1)%5, 1 if i<4 else -1),
               (i+5,(i+2)%5+5,1 if i<3 else -1),(i,i+5,1)))
 gauge=[-1 if i in (1,2,3) else 1 for i in range(10)]
 assert all(not(set(W[i])&set(W[j])) for i,j,_ in base)
 assert all(a==-bg(W[i],W[j])*gauge[i]*gauge[j] for i,j,a in base)
 for i,j in combinations(range(10),2):
  if set(W[i])&set(W[j]): continue
  p=(0,2,1,3,4,5)
  a,b=W[i],W[j]
  aa,bb=tuple(p[x] for x in a),tuple(p[x] for x in b)
  va,vb=tuple(sorted(aa)),tuple(sorted(bb))
  assert bg(va,vb)==-eps(aa)*eps(bb)*bg(a,b)
 assert len(base)==15
 print("Pfaffian voltage in both parity phases gives G(10,2).")


def check_order_eight():
 edges=list(combinations(range(8),2))
 base=111547136
 totals=[[],[]]
 for s in range(128):
  cut=s<<1
  out=[0]*8
  for k,(i,j) in enumerate(edges):
   forward=(base>>k)^(cut>>i)^(cut>>j)
   if forward&1:out[i]|=1<<j
   else:out[j]|=1<<i
  dp=[[0]*8 for _ in range(256)]
  for i in range(8):dp[1<<i][i]=1
  for m in range(1,256):
   for i,v in enumerate(dp[m]):
    a=out[i]&~m if v else 0
    while a:
     b=a&-a
     a^=b
     dp[m|b][b.bit_length()-1]+=v
  totals[s.bit_count()%2].append(sum(dp[-1]))
 assert [sum(x) for x in totals]==[20160,20160]
 assert [max(x) for x in totals]==[649,657]

if __name__=='__main__':
 check_order_eight()
 check_orbits()
 check_lift()
