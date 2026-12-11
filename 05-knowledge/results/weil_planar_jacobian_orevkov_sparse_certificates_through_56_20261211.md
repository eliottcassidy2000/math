# A descending sparse solve for Orevkov's boundary, through e=56

We exclude ten further individual cases of Adachi's [Orevkov boundary 𝔖(e)](https://hexagonmath.org/pdf/2612.01005v1#page=1), namely e=29,32,35,38,41,44,47,50,53,56. This extends the previous [full-parameter modular certificates](https://github.com/eliottcassidy2000/math/commit/696bcd8f4d5bee1af5cc61451fb2a25cac39a953). The method changes the four intermediate square solves, not the boundary equations. It does not resolve a complete congruence class, any wider set of possible counterexamples with the same degrees, or the planar Jacobian conjecture.

## Sparse intermediate elimination

Let d=4e and use the same normalization and variables as the [first five cases](https://github.com/eliottcassidy2000/math/commit/50ab9f9b6110767a3398064f8647194a356cfe28). The polynomial operator in each row is D_k A=3(y^2-1)A'-2kyA. For source F and descending j=k,...,0, with out-of-range coefficients zero, use
```
 (3j-2k) A_j = F_(j+1) + 3(j+2) A_(j+2).
```
At a nonzero pivot this fixes A_j. At j=2k/3, if present, retain the right side as a defect and set A_j=0 for the gauge. Retain F_0+3A_1 as the last defect. All other equations are already satisfied. Thus splitting any source into a trial polynomial and its one or two defects costs O(k) scalar operations in the coefficient field. It works in characteristic zero and modulo p>2d, since the nonresonant integer pivots have absolute value at most 2k.

In a row D_k A + sum_i b_i E_i = F, apply this linear operation separately to F and each E_i. Solve only the at-most-two-dimensional linear system on defects. Combine the trial polynomials with those scalars, and substitute the result back into the original bracket equation. The final row still uses the two parity-separated resonant moments rather than solving for a trial polynomial. This gives the same compatibility checks as before while not materializing the large elimination matrices.

## Verified cases

For each row, the nonzero leading moment polynomial retained degree, was squarefree, and did not vanish at 0 or ±1. The a=0 branch, when present, fails the separate second-row functional test. On every irreducible factor of the nonzero leading moment, the intermediate defect systems had their required pivots and at least one final moment was nonzero.

| e | p | Degrees of nonzero-root factors |
|---:|---:|:---|
| 29 | 233 | 1,1,15,15,17,17,22 |
| 32 | 257 | 2,2,4,12,16,60 |
| 35 | 281 | 3,3,100 |
| 38 | 307 | 3,3,4,6,6,8,8,10,10,12,20,24 |
| 41 | 331 | 2,2,2,3,3,8,16,19,19,25,25 |
| 44 | 353 | 1,1,4,6,6,57,57 |
| 47 | 379 | 4,6,6,8,12,14,18,37,37 |
| 50 | 401 | 1,1,2,2,2,10,42,90 |
| 53 | 431 | 2,6,10,70,72 |
| 56 | 449 | 2,2,6,13,13,18,114 |

For the characteristic-zero implication, make the leading moment monic over Z_(p) (its leading coefficient is a unit). The quotient by this monic polynomial is free and finite over Z_(p); its mod-p fiber is the product of the fields listed in the table. Each square defect determinant is invertible in every factor, hence a unit in that quotient; use its inverse when forming the next row. The two final residuals generate the unit ideal after reduction. They also generate it before reduction, by Nakayama applied to the finite Z_(p)-module quotient by those residuals. The conclusion is therefore a characteristic-zero incompatibility, not just failure to find a modular solution at some selected roots.

Older mechanisms: [the Yagzhev special-row audit](https://github.com/eliottcassidy2000/math/commit/d57e38ae4d42571e78690f9426842f135acf7842) suggests isolating degeneracy rather than folding it into a generic matrix; [the signed Pascal selector](https://github.com/eliottcassidy2000/math/commit/4c89c5dd7da00c039fa397ce055a6806d85aea3a) suggests tracking two possible nonzero residuals instead of demanding one universal selector; [endpoint Prony shared-node separation](https://github.com/eliottcassidy2000/math/commit/1135d7626e05825b8e76421acde7a7d49a39fab7) suggests using independent factor coordinates to rule out cancellation across roots.

### Replay

Run the code below with Python, SymPy and NumPy, passing the ten e values above as command-line arguments. For each listed case the first attempted prime already works. NumPy is used only for exact integer convolution and reduction; the dimension and modulus bound prevents signed-64-bit overflow. As a backward control, passing 26 reproduces the previous certificate.

```python
import sys, warnings
from math import comb
from fractions import Fraction
from sympy import Poly, symbols, QQ, GF, nextprime
from sympy.utilities.exceptions import SymPyDeprecationWarning
warnings.filterwarnings("ignore",category=SymPyDeprecationWarning)
x=symbols("a")
import numpy as np
class Ext:
 def __init__(self,f):
  self.f=f.monic(); self.p=int(f.get_modulus()); self.n=f.degree()
  p,n=self.p,self.n
  assert 2*n*n*(p-1)**3<2**63
  g=np.array([int(self.f.nth(i))%p for i in range(n)],dtype=np.int64)
  self.red=np.zeros((max(1,2*n-1),n),dtype=np.int64)
  self.red[:n,:]=np.eye(n,dtype=np.int64)
  for i in range(n,2*n-1):
   q=self.red[i-1]
   self.red[i]=((np.r_[0,q[:-1]] if n>1 else np.zeros(1,dtype=np.int64))-q[-1]*g)%p
  self.zero=Elt(self,0);self.one=Elt(self,1)
  self.generator=Elt(self,self.red[1] if n>1 else (-g[0])%p)
class Elt:
 def __init__(self,K,x):
  self.K=K
  if isinstance(x,np.ndarray): self.v=x
  else:
   self.v=np.zeros(K.n,dtype=np.int64)
   self.v[0]=int(x)%K.p
 def __bool__(self):return bool(np.any(self.v))
 def __neg__(self):return Elt(self.K,(-self.v)%self.K.p)
 def __add__(self,y):
  if not isinstance(y,Elt):y=Elt(self.K,y)
  return Elt(self.K,(self.v+y.v)%self.K.p)
 __radd__=__add__
 def __sub__(self,y):return self+(-y)
 def __rsub__(self,y):return (-self)+y
 def __eq__(self,y):return not (self-y)
 def __mul__(self,y):
  K=self.K
  if not isinstance(y,Elt):return Elt(K,(self.v*(int(y)%K.p))%K.p)
  if not self or not y:return K.zero
  return Elt(K,(np.convolve(self.v,y.v)@K.red)%K.p)
 __rmul__=__mul__
 def __truediv__(self,y):
  K=self.K
  if not isinstance(y,Elt):return self*pow(int(y)%K.p,-1,K.p)
  if not np.any(y.v[1:]):return self*pow(int(y.v[0]),-1,K.p)
  yy=Poly.from_list(list(map(int,reversed(y.v))),x,modulus=K.p).invert(K.f)
  T=Elt(K,np.array([int(yy.nth(i))%K.p for i in range(K.n)],dtype=np.int64))
  assert T*y==K.one
  return self*T

def moment_top(e):
 d=4*e; n=3*e+1
 w=[Fraction(1),Fraction(0)]
 for i in range(1,n):
  w.append(3*i*w[i-1]/(3*i-2*d))
 return Poly(sum(comb(n,i)*w[i]*(-x)**(n-i) for i in range(n+1)),x,domain=QQ)
def plus(*F):
 n=max((len(x) for x in F),default=1)
 return [sum((x[i] for x in F if i<len(x)),z) for i in range(n)]
def sm(c,f):return [c*b for b in f]
def mul(f,g):
 s=[z]*(len(f)+len(g)-1)
 for i,b in enumerate(f):
  for j,c in enumerate(g):
   s[i+j]+=b*c
 return s
def der(f): return [i*f[i] for i in range(1,len(f))] or [z]
def power(f,n):
 if len(f)==2 and f[1]==o:
  s=[o]
  for _ in range(n):s.append(s[-1]*f[0])
  return [comb(n,j)*s[n-j] for j in range(n+1)]
 t=[o]
 for _ in range(n):t=mul(t,f)
 return t
def br(k,f,l,g):
 return plus(sm(l,mul(g,der(f))),sm(-k,mul(f,der(g))))
def mon(j):return [z]*j+[o]
def solve(k, extras, rhs, drop=(), tag=''):
 # Descend through the links j+2 -> j. Return a trial solution and defects.
 def split(F):
  assert not any(F[k+2:])
  A=[z]*(k+3); defects=[]
  for j in range(k,-1,-1):
   r=(F[j+1] if j+1<len(F) else z)+3*(j+2)*A[j+2]
   c=3*j-2*k
   if not c:
    assert j in drop
    defects.append(r)
   else:
    assert j not in drop
    A[j]=r/c
  defects.append((F[0] if F else z)+3*A[1])
  return A[:k+1],defects
 parts=[split(F) for F in extras+[rhs]]
 q=len(extras)
 T=[[v[1][i] for v in parts] for i in range(len(parts[0][1]))]
 row=0
 for j in range(q):
  piv=next((i for i in range(row,len(T)) if T[i][j]),None)
  if piv is None:raise ArithmeticError(('singular extension columns',k,j))
  T[row],T[piv]=T[piv],T[row]
  inv=o/T[row][j];T[row]=[v*inv for v in T[row]]
  for i in range(len(T)):
   if i!=row and T[i][j]:
    c=T[i][j];T[i]=[a-c*b for a,b in zip(T[i],T[row])]
  row+=1
 if any(t[-1] for t in T[row:]):return None
 vals=[T[i][-1] for i in range(q)]
 A=plus(parts[-1][0],*(sm(-c,f[0]) for c,f in zip(vals,parts)))
 verify=plus(br(k,A,3,T3),*(sm(c,f) for c,f in zip(vals,extras)),sm(-1,rhs))
 assert not any(verify)
 return A,vals

def row_tests(k,rhs):
 assert k%3==0
 s=k//3
 even=z; w=o
 for j in range(0,k+2,2):
  if j<len(rhs): even+=w*rhs[j]
  if j+2<=k+1: w=w*(j+1)/(j+1-2*s)
 odd=sum((comb(s+j,s)*rhs[2*s+1+2*j] for j in range((k-2*s)//2+1)
          if 2*s+1+2*j<len(rhs)),z)
 return even,odd
def check(e,p):
 global K,a,z,o,T3,y0
 d=4*e; n=3*e+1; h=moment_top(e)
 assert p>2*d
 factor_a=(h.nth(0)==0)
 if factor_a:
  assert h.nth(1)!=0
  h=h.exquo(Poly(x,x,domain=QQ))
 red=Poly(sum(int(c.numerator)*pow(int(c.denominator),-1,p)*x**i for (i,),c in h.terms()),x,modulus=p)
 assert red.degree()==h.degree() and red.nth(0)!=0 and red.eval(1)!=0 and red.eval(-1)!=0
 ff=red.factor_list()[1];assert all(r==1 for f,r in ff)
 if factor_a:
  K=Ext(Poly(x,x,modulus=p)); z=K.zero;o=K.one;T3=[-o,z,o];a=z;y0=[-a,o]
  # Rigorous branch check: the first system has unique solution; the second
  # has zero lambda column because A_d is even. Nonzero c1 functional.
  V,_=solve(d,[],power(y0,n))
  dep=br(d,V,2,[-2*o]); fixed=br(d,V,2,[z,2*o])
  def functional(k,f):
   h=[o,z]
   for i in range(1,len(f)-1):h.append(3*i*h[i-1]/(3*i-2*k))
   return sum((a*b for a,b in zip(f,h)),z)
  assert not functional(d-1,dep) and functional(d-1,fixed)
 results=[]
 for f,_ in ff:
  K=Ext(f); a=K.generator; z=K.zero;o=K.one;T3=[-o,z,o];y0=[-a,o]
  V,_=solve(d,[],power(y0,n))
  W,[lam]=solve(d-1,[br(d,V,2,[-2*o])],sm(-1,br(d,V,2,[z,2*o])))
  T2=[-2*lam,2*o]
  Z,[M,B]=solve(d-2,[plus(br(d,V,1,[z,-o]),sm(e,power(y0,n-1))),br(d,V,1,[o])],sm(-1,br(d-1,W,2,T2)),drop=(2*((d-2)//3),))
  T1=[B,-M]
  U,[N]=solve(d-3,[sm(e,power(y0,n-2))],sm(-1,plus(br(d-2,Z,2,T2),br(d-1,W,1,T1))))
  R,[b]=solve(d-4,[sm(-1,power(y0,n-3))],plus(sm(comb(e,2)*M*M,power(y0,n-2)),sm(-1,plus(br(d-3,U,2,T2),br(d-2,Z,1,T1)))))
  rhs=plus(sm(e*(e-1)*M*N,power(y0,n-3)),sm(-1,plus(br(d-4,R,2,T2),br(d-3,U,1,T1))))
  assert any(row_tests(d-5,rhs))
  results.append(f.degree())
 print("PASS",e,p,"a=0", factor_a,"factor-degrees",results,flush=True)
 return True
if __name__=="__main__":
 for e in map(int,sys.argv[1:]):
  p=int(nextprime(8*e))
  for _ in range(12):
   try:
    check(e,p)
    break
   except (ArithmeticError,AssertionError,TypeError) as why:
    print("RETRY",e,p,type(why).__name__,str(why),flush=True)
    p=int(nextprime(p))
  else: raise ArithmeticError(("no good prime",e))

```
