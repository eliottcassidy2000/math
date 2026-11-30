import itertools as I
from math import gcd
import sympy as S
T=S.symbols('T')
def coeffs(p,d):
    if d==1:return [0]
    for tip in range(1,p**d):
        a=[tip//p**i%p for i in range(d)]
        if a[0] and S.Poly(T**d+sum(c*T**i for i,c in enumerate(a)),T,modulus=p).is_irreducible:return a

def field(p,d):
    q=p**d
    f=coeffs(p,d)
    def digits(a):return tuple(a//p**i%p for i in range(d))
    v=[digits(a) for a in range(q)]
    weights=[p**i for i in range(d)]
    def enc(a):return sum(c*j for c,j in zip(a,weights))
    def mul(a,b):
        w=[0]*(2*d-1)
        for i,c in enumerate(v[a]):
            if c:
                for j,e in enumerate(v[b]):w[i+j]+=c*e
        for i in range(2*d-2,d-1,-1):
            h=w[i]%p
            if h:
                for j,c in enumerate(f):w[i-d+j]-=h*c
        return enc([c%p for c in w[:d]])
    def powr(a,n):
        r=1
        while n:
            if n&1:r=mul(r,a)
            a=mul(a,a);n//=2
        return r
    divs=list(S.factorint(q-1))
    g=next(a for a in range(1,q) if all(powr(a,(q-1)//b)!=1 for b in divs))
    P=[1];L=[-1]*q
    for i in range(q-1):
        L[P[-1]]=i
        if i<q-2:P.append(mul(P[-1],g))
    def ch(a):return 0 if not a else (-1 if L[a]&1 else 1)
    def C(a,b):return a//p*p+(a+b)%p
    def X(a,b):return 0 if not a or not b else P[(L[a]+L[b])%(q-1)]
    def add(a,b):return enc([(v[a][i]+v[b][i])%p for i in range(d)])
    return q,ch,C,X,add

import sympy as S
T=S.symbols('T')
for p in [5]:
 a=(-13*pow(8,-1,p))%p;b=(-5*pow(4,-1,p))%p
 if a in [2,p-2] or b in [2,p-2] or a==b:continue
 for m in [0,1,2]:
  g=1<<m
  if p**g>50000:continue
  tr=[]
  for d in range(1,g+1):
   q,ch,C,X,_=field(p,d); sm=0
   for x in range(q):
    y=x
    for _ in range(m):y=C(X(y,y),-2)
    sm-=ch(C(x,2))*ch(C(y,-a))*ch(C(y,-b))
   tr.append(sm)
  co=[1]
  for j in range(1,g+1):
   v=-sum(co[j-k]*tr[k-1] for k in range(1,j+1));assert v%j==0
   co.append(v//j)
  L=sum(co[j]*T**j for j in range(g+1))+sum(co[j]*p**(g-j)*T**(2*g-j) for j in range(g))
  ap=-sum((z if z!=p-1 else -1) for x in range(p) for z in [pow((x**3-36*x)%p,(p-1)//2,p)])
  print(p,m,tr,S.factor(L),S.rem(L,1-ap*T+p*T*T,T))
  expected=[0,16*T/5+S.Rational(8,5),-192*T/125-S.Rational(16,125)]
  assert S.expand(S.rem(L,1-ap*T+p*T*T,T)-expected[m])==0
f=lambda t:t*t-2
X=S.symbols('X')
P=(X+S.Rational(13,8))*(X+S.Rational(5,4))
for n in range(4):
 F=S.Poly(P,X)
 assert F.degree()==2**(n+1) and S.gcd(F,F.diff()).degree()==0
 assert F.eval(-2)!=0
 P=S.expand(P.subs(X,f(X)))
u,y=S.symbols('u y')
assert S.expand(((X+2)*((X+S.Rational(13,8))*(X+S.Rational(5,4)))).subs(X,u-S.Rational(13,8))-(u**3-S.Rational(9,64)*u))==0
for n in range(7):
 a=2**n
 assert 1+2*sum(__import__('math').comb(a,i)*__import__('math').comb(a,j) for i in range(1,a+1) for j in range(1,a+1) if not (i+j)%2)==(2**a-1)**2+2
print('Four split levels, exact E6 prototype, first two no-growth factors, and seven tournament levels verified.')
