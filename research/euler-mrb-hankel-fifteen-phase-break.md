# Exact break of the 15-step MRB Hankel sign pattern

Read Burns's [hypercube paper](https://marvinrayburns.com/ThegeometryV11.pdf), [odd-Fourier/residue manuscript](https://www.academia.edu/175280204/A_Convergent_Greedy_Residue_with_Geometry_Ramanujan_and_Michele_Nardellis_Version), and [moment-functional announcement](https://www.linkedin.com/posts/marvin-ray-burns-27a39329_the-mrb-moment-functional-and-its-jacobi-activity-7506551113245044737-Mpar) alongside the archive's [Laplace and Poisson construction](https://github.com/eliottcassidy2000/math/blob/c2d36cf6f155c0d6910fce19dc70e0803f2a6984/research/level-five-converse-gaussian-mrb-quotients.md). The attachment hexagon:2612.05537v1 is Christopher D. Long's Gaussian homogenization paper, not one of Burns's papers. Its relevant method is retaining signed phases through composition, before taking an absolute value. There is no implication between the Gaussian bound and the Hankel coefficients.

Let a_j=j^(1/j)−1, d_n=det(a_(i+j+2))_(0≤i,j<n), d_0=1, beta_n=d_(n+1)d_(n−1)/d_n². Burns reported that sgn(d_(n+15))=−sgn(d_n) throughout the tested range through order 40, and asked about the next predicted positive beta at n=45. The first determinant sign failure is n=31, comparing orders 31 and 46, which are *both positive*. In particular beta_45<0. The first new positive beta is beta_47>0. Through n=84 all the positive indices are exactly 15,30,47,62,63,69,79,80. The determinant signs at orders 44 through 49 are −,−,+,+,+,−.

## The companion that makes the signed Gram form exact

The archived inverse Laplace transform f(t) of a_s is the sum of the convolution powers of −log(t)−EulerGamma divided by successive factorials. Consequently the moment functional has a finite signed measure on (0,1),

\[
 d\mu(x)=x f(-\log x)\,dx,\qquad L(x^n)=a_{n+2},\quad C_{MRB}=\int_0^1 \frac{d\mu(x)}{1+x}.
\]

There is no positive Gram assumption. For example a_3>a_2 already contradicts a positive measure on [0,1]. The prior analytic Laplace proof supplies weighted integrability, so the resolvent calculation does not require postulating an extension of the formal moment functional. The real absolute-value averaging used in the attached Gaussian problem is a different operation.

For monic formal orthogonal p_n, put q_(n−1)(z)=∫(p_n(z)−p_n(x))/(z−x) dμ(x). Orthogonality to degrees below n shows the exact signed Padé remainder, whenever p_n(z)≠0:
\[
 \int\frac{d\mu(x)}{z-x}-\frac{q_{n-1}(z)}{p_n(z)}
 =\frac{1}{p_n(z)^2}\int\frac{p_n(x)^2}{z-x}\,d\mu(x).
\]
Indeed p_n(z) times the single-p numerator differs from the double-p numerator by the integral of p_n(x) times a polynomial in x of degree at most n−1. At z=−1 this compares directly to MRB after changing sign. This retains the weighted signed quadratic form that the determinant phase alone cannot provide. It supplies no general error sign or irrationality proof.

## Reproducible integer certificate

The decimal routine proposes each root bracket. The next line verifies it with two exact powers, so no transcendental rounding or floating determinant sign is trusted. Elimination uses integer interval bounds rounded outward. In LDL-type elimination the sign of pivot n is sgn(d_(n+1)/d_n), with zero-based pivot index n; consecutive pivots determine sgn(beta_n). All 85 intervals exclude zero.

```python
from decimal import Decimal, localcontext
# Exact fixed-point intervals, with outward integer rounding at each operation.
N=85
B=10**500
def add(x,y): return x[0]+y[0],x[1]+y[1]
def sub(x,y): return x[0]-y[1],x[1]-y[0]
def mul(x,y):
    z=[i*j for i in x for j in y]
    return min(z)//B,-((-max(z))//B)
def div(x,y):
    assert y[0]>0 or y[1]<0
    pairs=[(B*i,j) for i in x for j in y]
    return min(i//j for i,j in pairs),max(-((-i)//j) for i,j in pairs)
a=[]
for j in range(2,2*N+1):
    with localcontext() as ctx:
        ctx.prec=530
        h=int((Decimal(j).ln()/j).exp()*B)
    assert h**j<=j*B**j<(h+1)**j
    a.append((h-B,h+1-B))
M=[[a[i+j] for j in range(N)] for i in range(N)]
piv=[]
d=[1]
for k in range(N):
    b=M[k][k]
    assert b[0]>0 or b[1]<0, k
    s=1 if b[0]>0 else -1
    piv.append(s)
    d.append(d[-1]*s)
    for i in range(k+1,N):
        t=div(M[i][k],b)
        for j in range(i,N): M[i][j]=sub(M[i][j],mul(t,M[k][j]))
        for j in range(i+1,N): M[j][i]=M[i][j]
print('positive beta', [k for k in range(1,N) if piv[k-1]==piv[k]])
print('first determinant antiperiod failure (size index)',next(k for k in range(N-14) if d[k+15]!=-d[k]))
print('d44 through d49',d[44:50])
```
