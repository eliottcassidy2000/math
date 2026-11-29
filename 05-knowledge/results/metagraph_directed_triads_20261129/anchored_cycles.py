from itertools import combinations
from sys import argv
def rows(n,t):
    es=tuple((i,j) for i,j in combinations(range(n),2) if j-i>1)
    pos={e:i for i,e in enumerate(es)}
    ans=[0]*n
    for i,j in combinations(range(n),2):
       if j-i>1 and t>>pos[i,j]&1: ans[j]|=1<<i
       else:ans[i]|=1<<j
    return ans

def iso(a,b):
    n=len(a)
    da=[x.bit_count() for x in a];db=[x.bit_count() for x in b]
    def dfs(p):
        i=len(p)
        if i==n:return p
        for j in range(n):
          if j not in p and da[i]==db[j] and all((a[i]>>k&1)==(b[j]>>z&1) for k,z in enumerate(p)):
            res=dfs(p+(j,))
            if res:return res
    return dfs(())

from collections import defaultdict

def blue(n,a,closed):
 A=(1<<n)-1
 def dfs(p,left,choices):
    if not left:
       path=p+tuple(n-1-i for i in p[::-1])
       if not a[path[n//2-1]]>>path[n//2]&1: return
       if (a[path[-1]]>>path[0]&1)==closed: yield path
       return
    for j in range(n):
       if choices>>j&1:
          L=left & ~(1<<j|1<<(n-1-j))
          yield from dfs(p+(j,),L,L&a[j])
 yield from dfs((),A,A)

def typ(a):
   d=[r.bit_count() for r in a]
   return tuple(sorted((d[i],tuple(sorted(d[j] for j in range(len(a)) if r>>j&1))) for i,r in enumerate(a)))

def search(n):
 es=tuple((i,j) for i,j in combinations(range(n),2) if j-i>1)
 total=(1<<len(es))-1;q=total^(1<<es.index((0,n-1)))
 e=q^total
 def comp(a,p):return sum(1<<k for k,(i,j) in enumerate(es) if a[p[i]]>>p[j]&1)
 E,Q=rows(n,e),rows(n,q)
 Eopts=defaultdict(list)
 for p in blue(n,E,0):
   r=comp(E,p)
   Eopts[typ(rows(n,r))].append((p,r))
 Qn=0;ans=[]
 for p in blue(n,Q,1):
   Qn+=1
   r=comp(Q,p);T=rows(n,r)
   for z,t in Eopts.get(typ(T),()):
      if iso(rows(n,t),T):
         ans.append((z,p,t,r))
 assert len(ans)==(2 if n==6 else 1)
 for pe,pq,bmask,balt in ans:
   B=rows(n,bmask)
   assert all(typ(a)!=typ(b) or iso(a,b) is None for a,b in combinations((E,Q,B),2))
   objs=(E,B,Q)
   # All three must support a closed Hamiltonian frame and hence be strong.
   assert all(next(blue(n,T,1),None) is not None for T in objs)
   print(n, 'E frame',pe,'Q frame',pq,flush=True)
 print(n, 'options',sum(map(len,Eopts.values())),Qn,'hits',len(ans),flush=True)

if __name__=='__main__':
 for n in range(6,1+(int(argv[1]) if len(argv)>1 else 20),2):search(n)
