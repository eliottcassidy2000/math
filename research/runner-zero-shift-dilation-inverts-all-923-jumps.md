# Zero-shift dilation identifies all 923 independent jumps on the 1848 grid

[Transfer 2552](https://github.com/eliottcassidy2000/each-problem/commit/feb3dcff31c6aff54c7d3acc62f2bf7484ab86dc) decides independence for **all** shifts by active conductor pairs. There is a different inverse question: what can be recovered by measuring **one** shift but varying the dilation?

**Finite exact answer for that example.** Set $L=1848$. Let $g(t)$ indicate that the largest circular gap between $0,t,\ldots,9t$ exceeds $1/7$. For *every* even real step function $f$ on the circle with walls in $\mathbb Z/L$, the 923 ordinary zero-shift covariances at $w=1,\ldots,923$ recover $f$ up to an additive constant and changes on a null set. This is the minimum number of linear measurements for this class.

For $f(t)=1_{\{\min_{p\in\{1,11,12\}}\|pt\|\ge1/14\}}$, zero-shift covariance vanishes exactly when

$$
 231\mid w\quad\text{or}\quad w\equiv\pm532\pmod{1848}.
$$

The second alternative is *not* all-shift independence. In fact $28$ and $532$ have gcd 28 with $L$ and hence the same active pairs even frequency by frequency, but only the latter cancels. Thus the support alone cannot decide zero-shift vanishing, yet the full list of signed measurements even decodes the original jumps.

## General test

Write $H(t)=\int_0^t(g-\int g)$, extended periodically. For any integrable even $g$, $H$ is continuous and odd. Put $D(w)=w\operatorname{Cov}(f(t),g(wt))$ for uniform $t$ and positive integer $w$. Integrate on the constant cells of $f$ to get

$$D(w)=-\sum_{a\bmod L}J_a H(wa/L)
      =-2\sum_{1\le a<L/2} J_a H(wa/L),$$

where $J_a$ is the right-minus-left jump. The second equality uses $J_{-a}=-J_a$. Conversely every odd vector of jumps integrates to an even step function modulo constants: its sum is zero and the reflected function has the same jumps and mean. Thus $D$ is an odd array modulo $L$, and the matrix $A_{w,a}=H(wa/L)$ with $1\le w,a<L/2$ gives exactly the inverse problem. A non-even input cannot be recovered: its odd part is invisible.

**Smaller determinant test, all grids.** For $d\mid L,\ d>2$, define
$$
 h_d(k)=d^{-1}\sum_{r\bmod d}H(r/d)e^{-2\pi i kr/d}.
$$
The matrix is invertible iff for each such $d$ and each odd multiplicative character $\chi$ of the units modulo $d$,
$$\sum_{k\in(\mathbb Z/d)^\times}h_d(k)\chi(k)\ne 0.$$

Proof: extend both arrays oddly and take additive Fourier coefficients of the output as a function of $w$. Group inputs by $a/L=b/d$ in lowest terms. A column $H(wb/d)$ contributes only to frequencies with reduced denominator dividing $d$, so the operator is block triangular in a divisibility order. At the frequency $k/d$ in lowest terms its normalized coefficient is $h_d(kb^{-1})$. Thus each diagonal block is multiplicative convolution on the odd part of the units, diagonalized by exactly the odd characters. Inverting the character only permutes the tests. This is a rank criterion; individual numerical covariances still require phase and magnitude.

## Integer checks

The grid for $g$ has size $D_0=17640$: order changes and crossings of $1/7$ occur at multiples of $1/(7j)$ for $1\le j\le9$. The good-phase walls for $f$ lie on the $L$ grid. The following independent replay uses cell midpoints, with common denominator $M=194040$. The array h stores $M^2 H(i/L)$. It gives $M^2 D(28)=-1229437440$ and $M^2 D(532)=0$. All 923 pivots exist modulo 1000003, proving full rational and real rank. Exact divisions are not needed: each inverse pivot is a unit; intermediate products fit signed 64-bit arithmetic.

```python
import numpy as np
from math import gcd
L,D,M=1848,17640,194040
def gap(t,m):
 a=sorted((t*j)%m for j in range(10))
 return 7*max(v-u for u,v in zip(a,a[1:]+[m+a[0]]))>m
def good(t,m):
 return all(14*min(i*t%m,(-i*t)%m)>=m for i in [1,11,12])
def arcs(m,test):
 z=[]
 for i in range(m):
  if test(2*i+1,2*m):
   if z and z[-1][1]==i:z[-1][1]+=1
   else:z.append([i,i+1])
 return z
f=arcs(L,good)
g=arcs(D,gap)
W=[(a*M//D,b*M//D) for a,b in g]
G=sum(b-a for a,b in W)
def H(x):return M*sum(max(0,min(x,b)-a) for a,b in W)-G*x
h=np.array([H(i*M//L) for i in range(L)])
print('odd',max(abs(h+h[-np.arange(L)])))
i=np.arange(1,L//2)
A=h[np.outer(i,i)%L]
def rank(A,p):
 B=A.copy()%p
 r=0
 for j in range(len(B)):
  ix=np.flatnonzero(B[r:,j])
  if ix.size==0:continue
  B[[r,r+ix[0]]]=B[[r+ix[0],r]]
  B[r,j:]=B[r,j:]*pow(int(B[r,j]),-1,p)%p
  B[r+1:,j:]=(B[r+1:,j:]-B[r+1:,j,None]*B[r,j:])%p
  r+=1
 return r
print('rank',rank(A,1000003))

def delta(w):
 return sum(int(h[w*b%L]-h[w*a%L]) for a,b in f)
print(delta(28),delta(532))
print([w for w in range(L) if not delta(w)])
print('max',max(abs(h)))
print('gcds',[(w,gcd(w,L)) for w in [28,532]])
```

Output: oddness defect 0, rank 923, the two numerators above, zeros [0,231,462,532,693,924,1155,1316,1386,1617], maximum absolute scaled sample 804988800. This proves identifiability, not numerical stability or an unrestricted Lonely Runner bound.
