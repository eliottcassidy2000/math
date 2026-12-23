# Finite-product versus spectral-zeta determinant anomaly and exact half-scale repair (137)

Manifest only: 000137-collisions-unlikely-np-hard, tree 55facff62951b59f4adda89c5af126b59eed1334. Independent public finite graph determinant mathematics, not cryptographic analysis or polynomial-hierarchy claim. The previous [136](https://github.com/eliottcassidy2000/math/commit/07c42dddaa73ee4db80b3f972306295f9a616f71) computed the limiting spectral zeta determinant. Here compute the exact finite integer-graph product and compare. The discrepancy has a literal rational height, equal to the constant heat coefficient from 135. One common half-scale removes it for both full topology families.

## Finite normalized-Laplacian pseudodeterminant
Let E_h=m4^h, V_h=1+m(4^h-1)/3, m=1,2. Let p_h be the product of all nonzero eigenvalues of normalized graph Laplacian L_h. At h=1 the eigenvalues are 0,2 and possible ones, so p_1=2.
For h>=2 use exact spectral decimation of 126. Every old adjacency eigenvalue lambda in (-1,1) yields two Laplacian eigenvalues whose product is 1-(1+lambda)/2 = (1-lambda)/2. Old lambda=1 gives 0,2 (retain only 2); old lambda=-1 gives no nonzero adjacency descendants, and all additional zero-adjacency eigenvalues give Laplacian value one. Thus p_h=p_(h-1)*2^(-(V_(h-1)-2)). Geometric summation yields
 log2 p_h = (1+m/3)h - (m/9)4^h + m/9.
This also follows independently from the graph matrix-tree identity p_h = (sum degrees)*tau/prod degrees, tau=4^(V_h-1), degree of initial vertex m2^(h+1), and a vertex born at u>=1 degree 4*2^(h-u) with multiplicity m4^(u-1).

When scaling L_h by 4^h as in 135, the finite log pseudodeterminant is exactly
 log2 det'(4^h L_h) = m4^h(2h/3-1/9) + h(1-m/3)+m/9.
Subtract the two explicitly divergent expressions and retain the exact finite part m/9. This is a specified renormalization, not an arbitrary comparison of separately divergent products.

## Exact discrepancy and half normalization
From 136 the limiting spectral zeta determinant has log2 D_zeta=(5m-9)/18. Therefore
 finite-product finite part minus spectral-zeta log2 determinant = m/9-(5m-9)/18=(3-m)/6.
The right side is exactly the heat constant of 135. This anomaly diagnoses the loss incurred by passing from finite product to infinite spectral regularization. No misuse of an ordinary product limit is necessary.

More generally scale by 4^(h+alpha). The finite part changes by -2alpha m/3, from the exact finite rank m(4^h-1)/3. On the continuum side, scale the limiting positive eigenvalues by 4^alpha; the log2 zeta determinant changes by 2alpha Z_m(0)=-alpha(m+3)/3. Thus the difference becomes
 (1+2alpha)(3-m)/6.
For m=1 and2, the UNIQUE common normalization that agrees is alpha=-1/2, i.e. divide the dyadic scaled Laplacian by TWO. This is a literal 1/2 comparison and exact common-scale repair. Examples: at m1 finite part before repair1/9 vs zeta -2/9; dividing by two makes both 4/9. At m2 before repair2/9 vs zeta1/18; dividing by two makes both 8/9. All exponents are base-two logarithms.

## Direct graph product check
```python
from fractions import Fraction as F
for m in [1,2]:
 for h in range(1,10):
  V=1+m*(4**h-1)//3
  # log2 (sum degree * number of trees / degree product)
  E=m*4**h
  logprod=(h+1) + sum(m*4**(u-1)*(2+h-u) for u in range(1,h+1))
  logp=1+2*h+2*(V-1)-logprod # initial m cancels
  assert logp==h*(1+F(m,3))-F(m,9)*4**h+F(m,9)
  scaled=logp+2*h*(V-1)
  assert scaled==m*4**h*(F(2*h,3)-F(1,9))+h*(1-F(m,3))+F(m,9)
 for alpha in [F(0),F(-1,2),F(1)]:
  fp=F(m,9)-2*alpha*m/3
  z=F(5*m-9,18)-alpha*(m+3)/3
  assert fp-z==(1+2*alpha)*F(3-m,6)
```

Roots: [Moore normalized integer determinant](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/moore57-cycle-determinant-normalized-integer-recurrences.md) removes powers of two *before* comparison; [oriented central cocharacter gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/determinant-central-gluing-parity-vs-marked-cocharacter.md) distinguishes unmarked parity from exact weights; [full trace-norm configuration sufficiency](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/determinantal-trace-norm-full-root-sufficiency-partial-budget.md) contrasts numerical aggregate with full configuration. The exact factor-of-two alignment is a toy spectral/height comparison relevant in spirit to absolute shtuka product inequalities, not their construction or a proof. No statement about the source's complexity claim or the stationary-center Rule30 prize follows.
