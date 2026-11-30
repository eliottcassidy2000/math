from itertools import combinations, product
from collections import Counter
def roots():
 for i,j in combinations(range(8),2):
  for s,t in product([-2,2],repeat=2):
   a=[0]*8;a[i],a[j]=s,t;yield tuple(a)
 for mask in range(256):
  if mask.bit_count()%2==0:yield tuple(-1 if mask>>i&1 else 1 for i in range(8))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
R=[a for a in roots() if a[0]-a[1]==2 and a[1]==a[2]]
def graph(rs):
 return {frozenset((i,j)) for i,j in combinations(range(len(rs)),2) if dot(rs[i],rs[j])==4}
A=[a for a in R if a[6]+a[7]==0];J=graph(A)
def cliques(n,g,k):
 return [frozenset(c) for c in combinations(range(n),k) if all(frozenset(e) in g for e in combinations(c,2))]
C=cliques(15,J,5)
assert len(C)==6
addr=[frozenset(j for j,c in enumerate(C) if i in c) for i in range(15)]
assert len(set(addr))==15 and all(len(a)==2 for a in addr)
assert J=={frozenset((i,j)) for i,j in combinations(range(15),2) if addr[i]&addr[j]}
old=frozenset(i for i,a in enumerate(A) if a[5]+a[7]==0)
blocks=[frozenset(b) for b in combinations(range(6),3) if old==frozenset(i for i,a in enumerate(addr) if len(a&frozenset(b))==1)]
assert len(blocks)==2
for p in range(6):
 star=frozenset(i for i,a in enumerate(addr) if p in a)
 assert len(star)==5 and len(star&old)==3
 assert len(cliques(15,J,6))==0
 rem=[addr[i] for i in range(15) if i not in star]
 disjoint=[(i,j) for i,j in combinations(range(10),2) if not rem[i]&rem[j]]
 assert len(disjoint)==15
 print("anchor",p,"old/new star:",len(star&old),len(star-old),"old/new off star:",len(old-star),15-len(old|star))
print("E7 J(6,2), E6 K3,3 line graph, and six exact Petersen complements")
def w(mask):return min(mask,63^mask)
S={w(x) for x in range(64) if x.bit_count()%2==0}
for A in ([0],[0,1,2]):
 m=sum(1<<a for a in A)
 f=lambda x: (x.bit_count()//2+(m&x).bit_count())%2
 assert all(f(x)==f(x^63) for x in S)
 assert all(f(x^y)^f(x)^f(y)==(x&y).bit_count()%2 for x,y in product(S,repeat=2))
 assert sum(f(x)==0 for x in S)==(6 if len(A)==1 else 10)
print("Quadratic refinements verified on all pairs of binary even-subset classes")

for p in range(6):
 IX={i for i,a in enumerate(addr) if p not in a}
 def ed(a,b):return [(i,j) for i,j in product(a,b) if i<j and not addr[i]&addr[j]]
 C6=ed(IX&old,IX&old);star=ed(IX-old,IX-old)
 def deg(E,I):return sorted(sum(v in e for e in E) for v in I)
 assert deg(C6,IX&old)==[2]*6 and deg(star,IX-old)==[1,1,1,3]
 assert len(ed(IX,IX))==15 and len(C6)+len(star)==9
print("Each Petersen complement splits into a cyclic-label 6-cycle and a noncyclic-label claw, with 6 bridges.")
