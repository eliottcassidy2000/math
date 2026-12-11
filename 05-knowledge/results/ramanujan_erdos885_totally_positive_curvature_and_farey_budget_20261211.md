# Erdős #885: a strictly totally positive curvature matrix and a Farey budget

**PROVED, necessary only.** Take any square-root grid for common factor
differences, with increasing anchors A_i=4N_i and increasing B_j=d_j^2,
and X_ij=sqrt(A_i+B_j) positive integers. Define the signed rectangular
difference between consecutive selected anchors by

    K_ij = X_(i+1,j) + X_(i,j+1) - X_(i,j) - X_(i+1,j+1).

One may choose any sublists before taking consecutive differences.
[Weil's scalar signs and parity](weil_erdos885_mixed_curvature_and_anchor_decks.md)
are the 1-by-1 conditions. **Every minor of K is strictly positive**, not
merely every entry. This applies before integrality too. For an integer
grid each k-by-k minor is therefore a positive multiple of g^k, with
g=2, or g=4 when all the selected d_j are even.

## Product curvature rather than a scalar bound

Write I_i=(A_i,A_(i+1)) and J_j=(B_j,B_(j+1)). Two integrations give

    K_ij=(1/4) integral_(I_i) integral_(J_j) (x+y)^(-3/2) dy dx.

The kernel is strictly totally positive in increasing x and y. To see
this, take the Laplace representation with weight t^(1/2)/Gamma(3/2)
and expand the determinant via continuous Cauchy–Binet. On ordered
t_1<...<t_k the two evaluation determinants of exp(-x t), one for x and
one for y, have the same constant sign (-1)^(k(k-1)/2) and are nonzero.
Indeed induction by dividing through by the first exponential and
applying Rolle shows that a nonzero combination of k exponentials has
at most k-1 zeros. Coalescing the x's shows the sign: its derivative
matrix factors into positive exponentials times the Vandermonde of
-t. The product in the integral is strictly positive; all integrals
converge since x+y>0. Finally integrate the kernel minors over the
ordered pairwise-disjoint I and J intervals. Multilinearity and Fubini
give exactly the minors of K and preserve strict positivity. For
integrality, X_ij=d_j mod 2; if all d_j are even, X_ij/2=N_i+d_j/2
mod 2 by the defining square identity. In both cases the rectangular
difference has the stated divisor.

In particular a flat matrix of positive rectangle marks can pass the
individual sign and divisibility checks but cannot occur. This is a
different necessary test from the higher scalar divided differences.
The condition concerns contiguous rectangle marks or ordered disjoint
intervals, not arbitrary overlapping rectangle lists.

## Exact finite strip budget

Use any three difference anchors d_0<d_1<d_2 and r+1 row anchors.
The r adjacent pairs (K_i0/g,K_i1/g) are positive integer pairs whose
reduced ratios strictly decrease by the 2-by-2 minors. Cancel the gcd
in each pair; the resulting vectors are distinct primitive pairs.
Let C_r be the sum of the r smallest values of a+b among coprime
positive pairs (a,b), keeping multiplicity. This is exact for the
abstract two-column integer minor constraint: take the r smallest
pairs and sort by decreasing ratio. It is not a sharpness claim for
actual square grids.

The resulting strip must satisfy

    g C_r <= sum_(ij) K_ij
          = X_(r,0)+X_(0,2)-X_(0,0)-X_(r,2)
          < (A_r-A_0)(B_2-B_0)/(4(A_0+B_0)^(3/2)).

The strict upper bound follows from the same integral over the entire
outer rectangle. At five candidate rows r=4, C_4=12 (heights 2,3,3,4),
versus 8 from eight independent positive cells. Thus the outer curl
must be at least 24, or 48 for three even differences. The test applies
after any anchor-subset selection and with the two axes interchanged
(using the common divisor for the chosen grid). For r=1,2,3,4,5 the
costs are 2,5,8,12,16.

As r grows, the number of primitive pairs of height t is phi(t) for
t>=2. Möbius inversion gives
sum_(2<=t<=T) phi(t)=3T^2/pi^2+O(T log T)
(by counting positive points in a triangle and summing the divisor
errors). Partial summation gives the weighted count
2T^3/pi^2+O(T^2 log T); taking a partial last layer changes it by
O(T^2). Hence

    C_r ~ (2*pi/(3*sqrt(3))) r^(3/2).

For a partially pinned strip there is a local upgrade: if two known
reduced ratios bracket t unresolved rows, the missing mass is at least
g times the sum of the t smallest primitive heights strictly inside
that rational interval. This gives an exact Farey-sieve rule with no
search-height assumption; enumerate primitive vectors in increasing
height until t are found. It is a rejection rule, not an existence test.

## Vintage sources and checks

The [July Fibonacci boxes reflection](../../07-reflections/fibonacci-boxes-farey-and-the-k4-matching-triple-opus-20260728.md)
uses several pairings rather than one gap summary; here the key survivor
is instead the ordered 2-by-2 minor and its primitive ratio. In the
[original Erdős–Rosenfeld paper §§2–3](https://matwbn.icm.edu.pl/ksiazki/aa/aa79/aa7944.pdf#page=3),
the odd-distance geometry leads to the square-root expression; Proposition
3.1 fixes two differences and factors a constant to obtain finitely many
anchors. The present test couples many adjacent anchor gaps before
performing that complete search. [Simon, Remark 1(a)](https://arxiv.org/pdf/1305.1173#page=5)
uses precisely the exponential/Laplace composition for positive
inverse-power kernels; interval integration and integer strip budgeting
are the additional steps here.

On the September four-by-four witness used by Weil, the 3-by-3 adjacent
curvature matrix is
[[1008,120,552],[312,60,348],[600,150,1170]], of determinant 5356800.
The replay checks all 475 minors of that grid and its first 25
homotheties, both parity regimes, and the shortest primitive costs.
The five-by-five existence question remains open.

```python
from itertools import combinations
from math import gcd, isqrt

N=[515504,3542528,6010004,19523504]
D=[872,4328,5003,11672]
def det(M):
    if not M:
        return 1
    return sum((-1)**j*x*det([row[:j]+row[j+1:] for row in M[1:]])
               for j,x in enumerate(M[0]))

checked=0
for s in range(1,26):
    squares=[[4*s*s*n+(s*d)**2 for d in D] for n in N]
    X=[[isqrt(x) for x in row] for row in squares]
    if [[x*x for x in row] for row in X] != squares:
        raise RuntimeError("not a square grid")
    K=[[X[i+1][j]+X[i][j+1]-X[i][j]-X[i+1][j+1]
        for j in range(3)] for i in range(3)]
    if det(K)!=5356800*s**3:
        raise RuntimeError(("det",s))
    g=4 if s%2==0 else 2
    for k in range(1,4):
        for I in combinations(range(3),k):
            for J in combinations(range(3),k):
                p=det([[K[i][j] for j in J] for i in I])
                if p<=0 or p%g**k:
                    raise RuntimeError((s,I,J,p))
                checked+=1
p=sorted(a+b for a in range(1,9) for b in range(1,9) if gcd(a,b)==1)
if p[:5]!=[2,3,3,4,4]:
    raise RuntimeError(p)
print(checked)
```
