from itertools import combinations,permutations,product
from math import isqrt
import sympy as S
def sq(n):return isqrt(n)**2==n
primes=[n for n in range(2,100) if all(n%i for i in range(2,isqrt(n)+1))]
A={2,3,5,7,11,13};B={17,19,23,31,47};C={29,41,59,71}
O=A|B|C
def edges(P):return [(a,b) for a,b in combinations(sorted(P),2) if sq(a+b)]
e=edges(primes);f=edges(O)
assert len(e)==24 and len(f)==14
assert sum((a in A)^(b in A) for a,b in f)==6
assert {(a,b) for a,b in e if a not in O and b not in O}=={(61,83)}
G={x:set() for x in primes}
for a,b in e:G[a].add(b);G[b].add(a)
assert {a for a in G if not G[a]}=={37,43,67}
while kill:=[a for a in G if len(G[a])<2]:
 for a in kill:
  for b in G.pop(a):G[b].discard(a)
assert {a for a in G if len(G[a])>2}=={3,23,47}
def walk(a,p):
 for b in G[p[-1]]:
  if b==a and len(p)>=3 and p[1]<p[-1]:yield p
  if b>a and b not in p:yield from walk(a,p+[b])
L=sorted(len(c) for a in G for c in walk(a,[a]))
assert L==[6,6,8,8,10,12]
print('Ogg cut 6; prime-25 core cycle lengths:',L)

q=lambda x:x[0]**2+x[0]*x[1]+x[1]**2
V={(m,n) for m,n in product(range(-2,3),repeat=2) if q((m,n)) in (0,1,3)}
assert len(V)==13
assert sum(q((m-r,n-s))==1 for (m,n),(r,s) in combinations(V,2))==24
assert sum(q(a)==3 for a in V)==6
print('Two induced 13-point grid patches, six real bridge edges, 25 vertices and 54 edges.')

u,y,z,g,h=S.symbols('u y z g h')
def board(mask):
 A=S.zeros(6,6)
 for k,(i,j) in enumerate(combinations(range(6),2)):
  if mask>>k&1:i,j=j,i
  A[i,j]=1
 return A
M,N=map(board,[73,8233])
def det(A,w):return S.expand((S.eye(A.rows)-S.diag(*w)*A).det(method='domain-ge'))
assert det(N,[y,u,z,u,u,u])-det(M,[y,u,z,u,u,u])==S.expand(-u*(y-u)*(z-u))
def gate(A):
 n=A.rows;B=S.zeros(n+2); B[:n,:n]=A; B[n,n+1]=1
 for i in range(n):B[n+1,i]=B[i,n]=1
 return B
assert det(gate(N),[y,u,z,u,u,u,g,h])-det(gate(M),[y,u,z,u,u,u,g,h])==S.expand(-u*(y-u)*(z-u)*(1+g*h*(2+u)))
def HP(A,V):return sum(all(A[i,j] for i,j in zip(p,p[1:])) for p in permutations(V))
for A,X,Y in [(M,13,208),(N,17,224)]:
 assert HP(A,range(6))==X
 assert sum(HP(A,[i for i in range(6) if j>>i&1])*HP(A,[i for i in range(6) if not j>>i&1]) for j in range(64))==Y
print('Six-site marked difference, strong gate, and two-path cover totals verified.')
