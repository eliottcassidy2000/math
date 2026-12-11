def sieve(N):
    f=list(range(N+1))
    P=[]
    for p in range(2,N+1):
        if f[p]==p:
            P.append(p)
            for x in range(p,N+1,p): f[x]-=f[x]//p
    return f,P
def lis(vals):
    import bisect
    v=[]
    for x in vals:
        j=bisect.bisect_left(v,x)
        if j==len(v): v.append(x)
        else: v[j]=x
    return len(v)
f,pr=sieve(1200)
checks=0
for N in range(4,151):
  P=[1]+[p for p in pr if p<=N]+[N+1]
  pset=set(P)
  g=[p-1 for p in P[:-1]]+[N+1]
  for filt in (lambda c:True,lambda c:c%2==1,lambda c:c%5<2):
    d=[0]+[-10**9]*(len(P)-1)
    for j in range(1,len(P)):
      for i in range(j):
        c=lis(f[n] for n in range(P[i]+1,P[j]) if n not in pset and filt(n) and g[i]<f[n]<g[j])
        d[j]=max(d[j],d[i]+c-(j-i-1))
    assert d[-1]==lis(f[n] for n in range(2,N+1) if n in pset or filt(n))-(len(P)-2)
    checks+=1
from math import isqrt
P=set(pr)
prev=(0,0)
for s in range(3,1100):
  for h in reversed(range(isqrt(s-1)+1)):
    if s-h not in P or s+h not in P: continue
    n=s*s-h*h
    f1=(s-1)**2-h*h
    assert n>prev[0] and f1>prev[1]
    if h: assert f1+1 <= (s-1)**2+1 <= s*s-s < n
    prev=(n,f1)
print(checks)
