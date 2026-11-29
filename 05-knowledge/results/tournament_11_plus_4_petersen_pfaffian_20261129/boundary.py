from itertools import combinations,product
from collections import Counter,defaultdict
def construct():
 c=[[0]*8 for _ in range(8)]
 for i in range(1,8):
  c[0][i]=1;c[i][0]=-1
 for i,j in permutations7():
  c[1+i][1+j]=1 if (j-i)%7 in (1,2,4) else -1
 d=[[0]*16 for _ in range(16)]
 for i,j in product(range(8),repeat=2):
  t=int(i==j)
  d[i][j]=c[i][j];d[i][j+8]=c[i][j]+t;d[i+8][j]=c[i][j]-t;d[i+8][j+8]=-c[i][j]
 flips=[1]+d[0][1:]
 return [[d[i][j]*flips[i]*flips[j] for j in range(1,16)] for i in range(1,16)]
def permutations7():
 return ((i,j) for i in range(7) for j in range(7) if i!=j)
a=construct()
assert all(sum(r)==0 for r in a)
assert all(sum(x*y for x,y in zip(a[i],a[j]))==15*(i==j)-1 for i,j in product(range(15),repeat=2))
res=Counter();ex={}
for W in combinations(range(15),4):
 key=tuple(sorted(sum(a[i][j]>0 for j in W) for i in W))
 ext=[j for j in range(15) if j not in W]
 u=Counter(sum((a[i][j]>0)<<k for k,i in enumerate(W)) for j in ext)
 v=tuple(sorted(u.values(),reverse=True))
 res[key,v]+=1
 ex[key,v]=W
assert sum(res.values())==1365
assert Counter({j:sum(n for (_,v),n in res.items() if v.count(2)==j) for j in range(4)})=={0:630,1:210,2:210,3:315}
assert all(max(v)<=2 for (_,v) in res)
print(len(res),sum(res.values()))
for k,n in sorted(res.items()):print(k,n,ex[k])
