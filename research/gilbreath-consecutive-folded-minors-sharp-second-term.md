# The price of positive folded minors without arbitrary deletions

Let $W_n$ be the least span of an increasing integer list with **n gaps** whose left-aligned array $D_{0,j}=g_j$, $D_{i+1,j}=|D_{i,j+1}-D_{i,j}|$, $0\le i+j\le n-1$, has positive cells and every fully present square minor at least half its main-diagonal product. Use increasing row and column order. Here we test consecutive windows, equivalently the one full triangular array: we do not recompute gaps after deleting intermediate sites.

With natural logarithms,
$$\boxed{\log W_n=\tfrac12 n^2\big(\log n-\log(4\log2)+\tfrac12\big)+o(n^2).}$$

Contrast the [double exponential price with arbitrary deletions](https://github.com/eliottcassidy2000/math/blob/d3cd4505f5f65ac136f4110c7f0d29c547926ee2/research/gilbreath-diagonal-margin-sharp-interpolation-law.md). The lower bound here is forced even by contiguous square minors. The construction gives every minor, not just contiguous ones. The span bound also constrains consecutive prime windows with the stated strong minor hypothesis. The construction is for integers, not actual primes; no Gilbreath assertion follows.

## Necessity: diagonal determinants pay for antidiagonal curvature

Write $x_{ij}=D_{i,j+1}/D_{ij}$ and $r_{ij}=x_{ij}/x_{i+1,j}$ where defined. The two-row tests give $r_{ij}\le1/2$, equivalently $|x_{i,j+1}-1|\ge2|x_{ij}-1|$.

For $j\ge1,i\ge2$ one always has $x_{ij}\ge2^{i-1}$. Indeed if $x_{0j}\ge1/2$ this follows by vertical doubling. Otherwise $|x_{0,j-1}-1|<1/2$, so $x_{2,j-1}\ge2$ and $|x_{2j}-1|\ge2$, forcing $x_{2j}\ge3$. Now use vertical doubling again. Thus in this region
$$\frac{x_{i+1,j}}{x_{i,j+1}}=\frac{1-1/x_{i,j+1}}{1-1/x_{ij}},\qquad
\log r_{ij}=\log r_{i+j-1,1}+O(2^{-i}).$$
Indeed the first identity follows by unfolding the two positive differences. Its log errors sum geometrically when moving down-left to column 1, for both numerator and denominator of $r$.

In any contiguous square block the determinant divided by its diagonal product is at most the product of $1-r_{ij}$ along its diagonal (excluding the last position). To see this, write $D[a,b]$ for the principal determinant on consecutive positions $a,\ldots,b$ within the block, with empty determinant 1. Desnanot–Jacobi and positivity of both off-principal minors give
$$D[a,b]D[a+1,b-1]\le D[a,b-1]D[a+1,b].$$
Hence each successive last pivot is at most its last-two-position pivot, proving the product bound. So $\sum r_{ij}\le\log2$ along the indicated diagonal.

Start the two largest possible contiguous squares at $(I,1)$ and $(I+1,1)$, where $I=\lceil 3\log_2 n\rceil$. Their diagonals step by two in $i+j$ and together meet every antidiagonal carrying $r_{k1}$ for $I\le k\le n-4$. Thus
$$\sum_{k=I}^{n-4}r_{k1}\le 2\log2+o(1).$$
Integrality gives $D_{I,1}\ge1$. All later factors in column 1 are $x_{i1}-1$, and $\sum_{i\ge I}|\log(1-1/x_{i1})|=O(2^{-I})$ up to the end of the column. Since no absolute difference exceeds the largest gap,
$$\log W_n\ge\log D_{n-2,1}\ge\sum_{k=I}^{n-4}(n-3-k)\log(1/r_{k1})-o(1).$$
For weights $w=1,\ldots,m=n-3-I$ of sum $S$, the last weighted sum is at least
$$S\log\frac{S}{2\log2+o(1)}-\sum_{w=1}^m w\log w$$
by weighted AM–GM applied to $r/w$. Using $\sum w\log w=(m^2/2)\log m-m^2/4+O(m\log m)$ gives the asserted lower bound. An unweighted constant ratio would lose part of the second term.

## Sufficiency: spend the budget in proportion to the remaining length

For sufficiently large $n$, use
$$a_k=4(\log 2)(1-n^{-1/4})(n-k)/n^2,\quad 0\le k\le n-3.$$
Put $g_0=1$, $q_0=n^4$, $q_{k+1}=\lceil q_k/a_k\rceil$ and $g_{k+1}=q_k g_k$ (the last gap uses $q_{n-2}$). The rounding contributes $O(n^2/n^4)$ in log and
$$\log\sum g_j\le O(n\log n)+\sum_{k=0}^{n-3}(n-2-k)\log(1/a_k).$$
The same weighted sum estimate gives the claimed asymptotic upper bound. The ordinary forward difference at $(i,j)$ differs relatively from $g_{i+j}$ by at most $(1+n^{-4})^i-1=O(n^{-3})$ by binomial expansion. In particular all these differences are positive and give the folded array itself.

Thus $r_{ij}\le(1+O(n^{-3}))a_{i+j}$. For a chosen square submatrix $M$ number its rows and columns from zero. Each adjacent cross ratio
$$b_{uv}=M_{u,v+1}M_{u+1,v}/(M_{uv}M_{u+1,v+1})$$
is a product of elementary $r$'s on its rectangle, hence $\le C/n$. Furthermore
$$\sum_u b_{uu}\le (1+O(n^{-3}))\sum_{2u\le n-3}a_{2u}\le(\log2)(1-n^{-1/4})+O(n^{-1}),$$
by the decreasing profile and the increasing index lists.

Divide out the diagonal by row scaling, then conjugate by a positive diagonal matrix to equalize each pair of opposite first off-diagonal entries at $\sqrt{b_{uu}}$. This preserves all cross ratios. The resulting matrix $I+E$ has entries at distance $d\ge1$ from the diagonal bounded by $(C/n)^{d^2/2}$: to bound an upper entry at distance $d$, multiply the entry just left of it by the last adjacent horizontal ratio, which is bounded by the corresponding first off-diagonal entry times $(C/n)^{d-1}$ by telescoping cross ratios downwards. Transpose for lower entries.

Consequently $\|E\|_\infty=O(n^{-1/2})$ in maximum absolute row sum. The log determinant expansion, valid for large $n$ by the norm bound, gives
$$\log\det(I+E)=-\tfrac12\operatorname{tr}(E^2)+O(n\|E\|_\infty^3)=-\sum_u b_{uu}+O(n^{-1/2}).$$
The $n^{-1/4}$ reserve dominates this error. The determinant is positive by continuity along $I+tE$, $0\le t\le1$, and at least $1/2$. Undo the scalings to conclude. This uniform estimate is why a diagonal sum of ratios, rather than a count of all permutations, recovers the sharp second term.

## Variants

For any other **fixed** diagonal fraction $0<\delta<1$ the formula simply replaces $4\log2$ with $4\log(1/\delta)$. Indeed vertical doubling becomes growth by $s=(1-\delta)^{-1}>1$. If $x_{0j}<1/2$, the previous ratio is greater than $\delta$, hence grows at least as fast as $\delta s^i$, forcing $x_{ij}\gg_\delta s^i$ by the within-row inequality from some fixed row on. Start the proof at $I=\lceil 3\log_s n\rceil+O_\delta(1)$ and replace $\log2$ by $\log(1/\delta)$ in both budgets and the construction. No uniformity as $\delta\to0$ is claimed.

## Finite check

For a simpler conservative profile $a_k=(n-k)/n^2$, the following passes all 8167 nonempty fully present minors combined for $n=4,\ldots,12$. This checks the fold and minor conventions, not the asymptotic error terms.

```python
from fractions import Fraction as F
from itertools import combinations
from math import prod
def det(M):
 if len(M)==1:return M[0][0]
 return sum((-1)**i*x*det([u[:i]+u[i+1:] for u in M[1:]]) for i,x in enumerate(M[0]))
def check(n):
 g=[1];q=n**4
 for j in range(n-1):
  g.append(q*g[-1])
  if j<n-2:q=-(-q*n*n//(n-j)) # use 1 rather than 4log(2)(1-n^-1/4)
 D=[g]
 for _ in range(n-1):D.append([abs(a-b) for a,b in zip(D[-1],D[-1][1:])])
 c=0;r=F(1)
 for k in range(1,(n+1)//2+1):
  for rows in combinations(range(n),k):
   for cols in combinations(range(n-max(rows)),k):
    M=[[D[i][j] for j in cols] for i in rows]
    r=min(r,F(det(M),prod(M[i][i] for i in range(k))))
    c+=1
 assert r>=F(1,2)
 print(n,c,float(r))
for n in range(4,13):check(n)
```
