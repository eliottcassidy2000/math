# Exact degree-four obstruction for Adachi's Orevkov data S(2)

Dec 10, 2026. **Result:** the necessary characteristic-zero Jacobian equation in [Adachi's Part II normal form](https://hexagonmath.org/pdf/2612.01005v1#page=26) has no solution for \(e=2\). This rules out Orevkov maps with the particular numerical boundary data \(\mathfrak S(2)\) (topological degree 18), using the geometric implications of Adachi's §§3–5. It does not rule out all degree-18 Keller maps, prove the planar Jacobian conjecture, or address the rest of the \(e\equiv2\bmod3\) family. Adachi's [Theorem 1.1 and §7(a)](https://hexagonmath.org/2612.01005v1) cover the \(e\equiv1\bmod3\) subfamily and report exploratory rank evidence for this other residue class. The certificate below is exact, not point sampling. The companion [Part I](https://hexagonmath.org/2612.00809v2) supplies the definition and boundary conventions.

## The upper equations and the two branches

Write \(a=y_0\), \(y=\alpha/\rho+a\), \(u=y-a\), and work with \(g/(2\varepsilon)\). The Jacobian of the forms \(\rho^k A(y)\) and \(\rho^\ell T(y)\) is
\[
 \rho^{k+\ell-2}\,[A,T]_{k,\ell},\qquad
 [A,T]_{k,\ell}=\ell T A'-kA T'.
\]
Thus \(D_k(A)=[A,y^2-1]_{k,3}\). The normal form (5.4), (5.5) and (6.1) gives \(T_3=y^2-1\), \(T_2=2(c_1y-\lambda)\), \(T_1=c_1^2-\lambda^2-2s-\mu_3y\); the constant term of \(t\) contributes no Jacobian. The degree-nine row is \(D_8(A_8)=u^7\). Applying its cokernel, with \(L(1)=1,L(y)=0\), \(L(y^{i+1})=3iL(y^{i-1})/(3i-16)\), gives
\[
 L(u^7)=a(405-135a^2+63a^4-13a^6)/13.
\]
If \(a=0\), the unique \(A_8=y^6/2-9y^4/4+27y^2/10-81/80\). The corresponding \(D_7\) cokernel evaluates \([A_8,2y]_{8,2}\) to \(567/11\) and \([A_8,-2]_{8,2}\) to zero. The degree-eight equation therefore forces \(c_1=0\), contradicting Adachi's Proposition 6.7.

For the remaining branch let \(F=13a^6-63a^4+135a^2-405\). Its monic reduction at 17 is \(f=a^6+3a^4-4a^2-5\). Modulo \(f\), \(a^{17^2}=-a^5-3a^3-6a\), \(a^{17^3}=-a\), and \(a^{17^6}=a\); the first two remainders minus \(a\) have gcd one with \(f\). This certifies irreducibility at 17 and hence over \(\mathbb Q\). Work in \(\mathbb Q[a]/F\), reducing at 17 only to check that a field element or pivot is not zero. This handles all six complex roots simultaneously. The square degree-eight coefficient matrix in \(A_7,\lambda\), with right-hand side proportional to \(c_1\), has full rank in the mod-17 field. Thus \(c_1=0\) would force \(\lambda=0\), excluded by Adachi's Proposition 6.8. Rescale to \(c_1=1\): equivalently divide the homogeneous unknowns of degrees \(k\) by \(c_1^{8-k}\) and parameters by their weights. Below write \(M=\mu_3\), \(N=\mu_2\), \(B=1-\lambda^2-2s\), and \(b\) for the linear coefficient of the monic quadratic \(\psi\), in the rescaled variables.

## Successive square solves and the obstruction

Write \(A_i\) for the coefficient of \(\rho^i\) in the homogeneous decomposition. The remaining necessary rows, before the degree-four obstruction, are
\[
\begin{array}{c|l}
8 & D_7(A_7)=-[A_8,T_2]_{8,2}\\
7 & D_6(A_6)=-2M u^6-[A_7,T_2]_{7,2}-[A_8,T_1]_{8,1}\\
6 & D_5(A_5)=-2N u^5-[A_6,T_2]_{6,2}-[A_7,T_1]_{7,1}\\
5 & D_4(A_4)=M^2u^5+b u^4-[A_5,T_2]_{5,2}-[A_6,T_1]_{6,1}.
\end{array}
\]
In degree seven remove the \(y^4\) coefficient of \(A_6\) by subtracting a constant multiple of \(t^2\) from \(g/(2\varepsilon)\). Its Jacobian with \(t\) is zero; its degree-six part is \(\rho^6(y^2-1)^2\). The leading unknown columns at degrees \(8,7,6,5\) then include, respectively, \(\lambda\), the pair \(M,B\), \(N\), and \(b\), moved to the left. Each linear system is square with full rank over \(\mathbb F_{17}[a]/f\), so each has a unique lift over \(\mathbb Q[a]/F\) with all pivot inverses regular at 17. The resulting residues are
\[
\begin{array}{c|l}
\lambda&-8a^5-4a^3-4a\\
 M&-5a^5-7a^3+3a\\
 B&-7a^4-2\\
 N&-5a^5+4a^3-3a\\
 b&4a^5-8a^3+3a.
\end{array}
\]

But the degree-four row must be
\[
 D_3(A_3)=2MN u^4-[A_4,T_2]_{4,2}-[A_5,T_1]_{5,1}.
\]
For every \(A_3\) of degree at most three, the coefficient of \(y^3\) in \(D_3(A_3)\) is zero: only the \(y^2\) input monomial could contribute, and its raising coefficient \(3\cdot2-6\) vanishes. Direct substitution in the already fixed right-hand side gives its \(y^3\) coefficient modulo 17 as
\[
                   2a^5-2a^3+2a\ne0 \pmod f .
\]
A second independent check uses ordinary derivatives directly in \((\alpha,\rho)\), with the solved forms substituted and \(\alpha/\rho=y-a\) only at the end. It gives the same obstruction. At 19 the same nonvanishing reading is \(-9a^5-9a^3-2a\), and direct rational elimination is also inconsistent. Because the preceding square systems fix the unknown values, this is not an inference from a failed parameter sample or from reducing arbitrary complex parameters mod 17. It excludes all solutions over characteristic zero. Terms of lower degree, including the constant coefficient of \(\psi\) and \(c_0\), cannot enter the obstructed row.

## Replay

The following standalone SymPy replay checks ranks by elimination over the degree-six field (default 17; run with 19 or 0 for another prime or the actual characteristic-zero quotient). The last row has two residual components; the first is also the direct \(y^3\) obstruction above.

```python
import sys
from sympy import Poly, symbols, QQ, GF
from sympy.polys.agca.extensions import FiniteExtension
p = int(sys.argv[1]) if len(sys.argv)>1 else 17
x = symbols('a')
f=Poly(405-135*x*x+63*x**4-13*x**6,x,domain=GF(p) if p else QQ).monic()
assert f.is_irreducible
print("f",f)
K=FiniteExtension(f)
a=K.generator
z=K.zero;o=K.one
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
 t=[o]
 for _ in range(n):t=mul(t,f)
 return t
def br(k,f,l,g):
 return plus(sm(l,mul(g,der(f))),sm(-k,mul(f,der(g))))
T3=[-o,z,o]; y0=[-a,o]
def mon(j):return [z]*j+[o]
def solve(k, extras, rhs, drop=(), tag=''):
 js=[i for i in range(k+1) if i not in drop]; cols=[br(k,mon(i),3,T3) for i in js]+extras
 for v in cols+[rhs]:
  if any(v[k+2:]):raise Exception("excess degree")
 def get(v,i):return v[i] if i<len(v) else z
 A=[[get(v,i) for v in cols+[rhs]] for i in range(k+2)]
 t=0
 for j in range(len(cols)):
  ind=next((i for i in range(t,len(A)) if A[i][j]),None)
  if ind is None: raise Exception(('rank defect',tag,j))
  A[ind],A[t]=A[t],A[ind]
  pivot=A[t][j]
  A[t]=[x/pivot for x in A[t]]
  for i in range(len(A)):
   if i!=t and A[i][j]:
    A[i]=[x-A[i][j]*y for x,y in zip(A[i],A[t])]
  t+=1
 res=[B[-1] for B in A[t:]]
 print("row",k+1,"extra", [str(A[len(js)+i][-1]) for i in range(len(extras))], "residual",[str(r) for r in res])
 if any(res):return None
 g=[z]*(k+1)
 for c,i in enumerate(js): g[i]=A[c][-1]
 return g,[A[len(js)+i][-1] for i in range(len(extras))]
V,_=solve(8,[],power(y0,7))
W,[lam]=solve(7,[br(8,V,2,[-2*o])],sm(-1,br(8,V,2,[z,2*o])))
T2=[-2*lam,2*o]
Z,[M,B]=solve(6,[plus(br(8,V,1,[z,-o]),sm(2,power(y0,6))),br(8,V,1,[o])],sm(-1,br(7,W,2,T2)),drop=(4,))
T1=[B,-M]
U,[N]=solve(5,[sm(2,power(y0,5))],sm(-1,plus(br(6,Z,2,T2),br(7,W,1,T1))))
R,[b]=solve(4,[sm(-1,power(y0,4))],plus(sm(M*M,power(y0,5)),sm(-1,plus(br(5,U,2,T2),br(6,Z,1,T1)))))
out=solve(3,[],plus(sm(2*M*N,power(y0,4)),sm(-1,plus(br(4,R,2,T2),br(5,U,1,T1)))),drop=(2,))

assert out is None
```

## Archive transfers

- [Universal tournament cokernel weights](https://github.com/eliottcassidy2000/math/commit/afdea0884ec083fc9941027ddb5c862dd05b838f) motivates taking an exact annihilating functional rather than testing selected equations or parameter values.
- [Permanent derivative and multilinear expansions](https://github.com/eliottcassidy2000/math/commit/228f0cd46e66b0aed8983ad1024ec676a248ea45) suggests checking the surviving degree-four row by a second direct derivative computation in the original coordinates.
- [Cocycle normal-form atlas](https://github.com/eliottcassidy2000/math/commit/a927c62bb91a6a891b2b0c9d714248fd0164998f) motivates quotienting by the harmless exact gauge before attributing inconsistency to the lower row. Here subtracting \(t^2\) removes the true homogeneous kernel and preserves all the original equations.
