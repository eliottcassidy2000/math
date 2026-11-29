from itertools import combinations,permutations
from math import isqrt

def pop(s):return s.bit_count()
def sub(s):
 t=s
 while True:
  yield t
  if not t:return
  t=(t-1)&s

def board(n,m):
 arcs=[0]*n
 for k,(i,j) in enumerate(combinations(range(n),2)):
  if m>>k&1:i,j=j,i
  arcs[i]|=1<<j
 return arcs

def data(A):
 n=len(A); H=[1]*(1<<n); C=[0]*(1<<n)
 cyc=[[] for _ in A]
 for m in range(1,1<<n):
  v=(m&-m).bit_length()-1
  idx=[i for i in range(n) if m>>i&1]
  H[m]=sum(all(A[i]>>j&1 for i,j in zip(p,p[1:])) for p in permutations(idx))
  if pop(m)>=3 and pop(m)%2:
   C[m]=sum(all(A[i]>>j&1 for i,j in zip((v,)+p,p+(v,))) for p in permutations(idx[1:]))
   if C[m]:
    for i in idx:cyc[i].append(m)
 return H,C,cyc

def controls():
 for n in range(3,6):
  edges=list(combinations(range(n),2))
  eidx={e:k for k,e in enumerate(edges)}
  tab=[data(board(n,m)) for m in range(1<<len(edges))]
  V=(1<<n)-1
  for m,(H,C,cyc) in enumerate(tab):
   for s in range(1,V+1):
    v=(s&-s).bit_length()-1
    assert H[s]==H[s^(1<<v)]+sum(2*C[t]*H[s^t] for t in cyc[v] if t&s==t)
   for marks in combinations(range(n),3):
    w=sum(1<<i for i in marks)
    delta=sum((-1)**pop(s)*H[V^s] for s in sub(w))
    assert delta>=0 and delta%2==0
    assert delta%4==2*(sum(C[s] for s in sub(V) if s&w==w)%2)
   for k,(i,j) in enumerate(edges):
    H2,C2,_=tab[m^(1<<k)]
    ij=(1<<i)|(1<<j)
    assert H2[V]-H[V]==sum(2*(C2[s]-C[s])*H[V^s] for s in sub(V) if s&ij==ij)
   if n>=4:
    for v in range(n):
     for tri in combinations(set(range(n))-{v},3):
      mask=sum(1<<eidx[tuple(sorted((v,i)))] for i in tri)
      assert sum((-1)**pop(s)*tab[m^s][0][V] for s in sub(mask))==0

def prime(p):
 return p>=2 and all(p%d for d in range(2,isqrt(p)+1))

def elliptic(p,r):
 Q={x*x%p for x in range(1,p)}
 ch=lambda n:0 if n%p==0 else 1 if n%p in Q else -1
 v=[sum(__import__('math').prod(1+ch(x-r[i]) for i in range(3) if s>>i&1)
        for x in range(p)) for s in range(8)]
 squares=[x for x in range(p) if all((x-y)%p in Q for y in r)]
 half=sum(all((x-y)%p in Q for y in r if x!=y) for x in r)
 N=p+1+sum(ch((x-r[0])*(x-r[1])*(x-r[2])) for x in range(p))
 assert v[:7]==[p,p,p,p-1,p,p-1,p-1]
 assert sum((-1)**(3-pop(s))*v[s] for s in range(8))==N-p-1
 assert v[7]==8*len(squares)+4*half
 return N,squares,v[7]

def main():
 controls()
 for p in range(11,400,8):
  if not prime(p):continue
  Q={x*x%p for x in range(1,p)}
  N,xs,_=elliptic(p,(0,1,3))
  M,ys,_=elliptic(p,(0,2,6))
  u,= [x for x in Q if x*x%p==p-2]
  assert (u+1)%p in Q if N%16==0 else (u+1)%p not in Q
  assert (N%16==0)!=(M%16==0)
  assert len(xs)%2==(N%16==0) and len(ys)%2==(M%16==0)
 assert elliptic(11,(0,1,3))==(16,[4],12)
 assert elliptic(11,(0,2,6))==(8,[],4)
 assert elliptic(59,(0,1,3))[0]==56
 print('three-deletion, three-star, cycle response and twist halving controls verified')
if __name__=='__main__':main()
