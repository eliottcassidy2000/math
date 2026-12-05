from itertools import product
from fractions import Fraction

def mm(a,b):
 return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)) for i in range(2))
I=((1,0),(0,1))
sordinary=((0,1),(1,0)); squot=((1,2),(0,-1))
rows=[
 ('A',0,4,1,3,1),('A',0,5,1,5,0),('A',0,7,1,6,1),
 ('B',2,3,6,4,0),('B',2,4,6,1,1),('B',2,5,6,7,1),
 ('C',3,1,3,7,1),('C',5,0,5,1,0),('C',3,2,5,2,1),
 ('D',4,0,7,3,1),('D',4,2,7,0,1),('D',4,6,7,6,0)]
C=[((0,4),(1,3),(3,1),(3,7),(7,3),(4,0)),
 ((0,5),(1,5),(5,1),(5,0)),
 ((0,7),(1,6),(6,1),(2,4),(4,2),(7,0)),
 ((2,3),(6,4),(4,6),(7,6),(6,7),(2,5),(5,2),(3,2))]
d={}
for p,a,b,c,e,k in rows:
 m=((-1,0),(k,1))
 d[(a,b)]=((c,e),m,p if a!=c else None)
 d[(c,e)]=((a,b),m,p if a!=c else None)
def calc(sign):
 out=[]
 for cut in C:
  w=I
  for i in range(0,len(cut),2):
   u,v=cut[i:i+2]
   dest,m,k=d[u]
   assert dest==v
   if k:
    m=tuple(tuple(sign[k]*z for z in t) for t in m)
   c=squot if tuple(sorted(v)) in [(2,5),(6,7)] else sordinary
   w=mm(mm(c,m),w)
   assert v[::-1]==cut[(i+2)%len(cut)]
  out.append(w)
 return out
signs=[dict(zip('ABCD',t)) for t in product((-1,1),repeat=4)]
def normalize(v,p):
 i=next(i for i,z in enumerate(v) if z%p)
 s=pow(v[i]%p,-1,p)
 return tuple(z*s%p for z in v)
def apply(M,v):
 return tuple(sum(m*x for m,x in zip(r,v)) for r in M)
R=[(1,a) for a in range(19)]+[(0,1)]
good=[s for s in signs if calc(s)==[I]*4]
assert good==[dict(A=-1,B=1,C=1,D=1)]
for s in signs:
 for M in calc(s):
  assert all(normalize(apply(M,v),19)==v for v in R)
assert all(apply(M,(1,0))==(1,0) for M in calc(good[0]))
print('only integral sign pattern',good,'all 16 projectively flat mod 19')
print('unsigned products',calc(dict.fromkeys('ABCD',1)))
