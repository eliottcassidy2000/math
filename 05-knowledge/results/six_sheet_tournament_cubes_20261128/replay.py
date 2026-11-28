from collections import Counter
from itertools import combinations, permutations
E=list(combinations(range(6),2)); idx={e:i for i,e in enumerate(E)}
T=[1,0,3,2,5,4]; M=sum(1<<idx[(i,i+1)] for i in (0,2,4))
perms=list(permutations(range(6)))
def act(X,p):
 y=0
 for j,(a,b) in enumerate(E):
  a,b=p[a],p[b]; y|=(((X>>j)&1)^(a>b))<<idx[tuple(sorted((a,b)))]
 return y
def H(X):
 dp=[[0]*6 for _ in range(64)]
 for i in range(6):dp[1<<i][i]=1
 for m in range(1,64):
  for i in range(6):
   if not dp[m][i]:continue
   for j in range(6):
    if (m>>j)&1:continue
    if ((X>>idx[tuple(sorted((i,j)))])&1)==(i>j):
     dp[m|1<<j][j]+=dp[m][i]
 return sum(dp[-1])
def cls(p):
 seen=set(); out=[]
 for i in range(len(p)):
  if i in seen:continue
  j=i;l=0
  while j not in seen:seen.add(j);j=p[j];l+=1
  out.append(l)
 return tuple(sorted(out,reverse=True))
left=set(range(1<<15)); hist={}
while left:
 x=min(left); orbit={act(x,p) for p in perms}
 stab=[p for p in perms if act(x,p)==x]
 kinds=tuple(sorted(Counter(cls(p) for p in stab).items()))
 hist[kinds]=hist.get(kinds,0)+1
 left.difference_update(orbit)
assert hist=={
 (((1,1,1,1,1,1),1),):41,
 (((1,1,1,1,1,1),1),((3,1,1,1),2)):10,
 (((1,1,1,1,1,1),1),((3,1,1,1),4),((3,3),4)):1,
 (((1,1,1,1,1,1),1),((5,1),4)):2,
 (((1,1,1,1,1,1),1),((3,3),2)):2
}
def edge(a,b):return tuple(sorted((a,b)))
K5={edge(a,b) for a,b in combinations(range(5),2)}
S=set()
for p in permutations(range(5)):
 C=frozenset(edge(p[i],p[(i+1)%5]) for i in range(5))
 S.add(frozenset((C,frozenset(K5-C))))
S=list(S)
K=[]
for p in permutations(range(5)):
 K.append(tuple(S.index(frozenset(frozenset(edge(p[i],p[j]) for i,j in C) for C in s)) for s in S))
seen=set()
orbits=0
for x in range(1<<15):
 if x not in seen:
  seen.update(act(x,p) for p in K);orbits+=1
assert orbits==280
print("56 ordinary classes and 280 marked classes checked.")

from itertools import combinations
from collections import Counter
for n in (6,7):
 E=list(combinations(range(n),2));idx={e:i for i,e in enumerate(E)}
 T=list(range(n));T[:6]=[1,0,3,2,5,4]
 M=[idx[(i,i+1)] for i in (0,2,4)]
 bar=[(idx[tuple(sorted((T[a],T[b])))],int(T[a]>T[b])) for a,b in E]
 classes=[(a,b,z)for a,(b,z)in enumerate(bar) if a<=b and a not in M]
 def H(x):
  rows=[0]*n
  for i,(a,b) in enumerate(E):
   if x>>i&1:a,b=b,a
   rows[a]|=1<<b
  D=[[0]*n for _ in range(1<<n)]
  for i in range(n):D[1<<i][i]=1
  for m in range(1,1<<n):
   for i,v in enumerate(D[m]):
    if not v:continue
    c=rows[i]&~m
    while c:b=c&-c;D[m|b][b.bit_length()-1]+=v;c^=b
  return sum(D[-1])
 count=Counter();plus=0; profiles=Counter()
 for w in range(1<<len(classes)):
  x=0
  for j,(a,b,z)in enumerate(classes):
   bit=w>>j&1;x|=bit<<a|(bit^z)<<b
  ys=[H(x|sum((w>>j&1)<<m for j,m in enumerate(M))) for w in range(4)]
  faces=sum(abs(a-b)==2 for a,b in combinations(ys,2))
  profiles[tuple(sorted(ys))]+=1
  if faces:plus+=1
  count[faces]+=1
 if n==6:
  assert profiles=={(1,1,1,1):6,(5,5,5,5):12,(29,29,29,33):24,
                    (33,33,37,37):12,(41,41,41,45):8,(45,45,45,45):2}
 else:
  assert count=={0:272,2:192,4:48}
print("64 six-site and 512 seven-site cubes checked.")
def cycle_profile(mask):
 A={(v,u)if mask>>i&1 else (u,v) for i,(u,v) in enumerate(E)}
 cy={}
 for k in (3,5,7):
  cy[k]=[]
  for S0 in combinations(range(7),k):
   for p in permutations(S0[1:]):
    z=(S0[0],)+p
    if all((z[i],z[(i+1)%k]) in A for i in range(k)):cy[k].append(set(z))
 for i in range(7):
  R={i}
  for _ in range(7):R|={v for u,v in A if u in R}
  assert len(R)==7
 return tuple(len(cy[k])for k in (3,5,7))+(sum(not(a&b)for a,b in combinations(cy[3],2)),)
assert H(1328)==133 and H(1329)==131
assert cycle_profile(1328)==(12,27,11,8) and cycle_profile(1329)==(12,26,11,8)
print("Strong witness and four cycle readouts checked.")
