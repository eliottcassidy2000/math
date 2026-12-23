# Closed factorial law for every odd symmetry-splitting coefficient (165)

Manifest only: 000165-ram-nondeterministic-linear-time, tree 9834b3afc82906aadc3a417abd0a0a78345e8c73. Independent matrix analysis. [164](https://github.com/eliottcassidy2000/math/commit/87c89716c8bc0211550e60c3cb56bd19fa835ac0) proved m-fold cyclic multiplet shifts at odd orders 2j+1 with Hilbert pivots. Here eliminate the remaining Gram-Schmidt computation.

Let P0 be the folded eigenpolynomial value at the moving endpoint. For every 0<=j<m the exact leading coefficient is
  C_(m,j)=|P0|² m prod_(r=1)^j(m²-r²) /
      [(j!)² (2j+1)² binom(2j,j)^4],
so Delta_j(eps)~C_(m,j) eps^(2j+1).
This comes from two mutually dual orthogonal polynomial norms: a discrete monic polynomial on m integer sites and continuous monic shifted Legendre on [0,1]. No factor depends on the unmarked order of the residue interval, only its length m.

## Discrete Rodrigues derivation
For 0<=j<m, let falling factorial (x)_j=x(x-1)...(x-j+1), and
  F_j(x)=(x)_j (x-m)_j.
Then p_j(x)=j!/(2j)! Delta^j F_j(x) is monic of degree j. Summing over x=0,...,m-1 and expanding the j-th forward difference, the endpoints vanish because F_j is zero at every x=0,...,j-1 and m,...,m+j-1. Thus for every polynomial g,
  sum_x g(x) Delta^j F_j(x)
   = (-1)^j sum_(t=j)^(m-1) F_j(t) nabla^j g(t).
It vanishes for degree g<j, proving discrete orthogonality. For g=x^j, the difference is j!. Since p_j is monic, its norm squared equals its inner product with x^j. Therefore
   H_(m,j)=||p_j||² = (j!)²/(2j)! sum_(t=j)^(m-1) (-1)^j F_j(t).
But (-1)^j F_j(t)=(j!)² binom(t,j) binom(m+j-1-t,j), and the Vandermonde convolution counts binom(m+j,2j+1). Hence
   H_(m,j)=(j!)^4/(2j)! binom(m+j,2j+1)
           = m prod_(r=1)^j(m²-r²)/[(2j+1)binom(2j,j)²].
The initial one/three/five values now read mechanically rather than requiring a separate numerical Gram-Schmidt algorithm.

In the endpoint jet sequence, all scalar derivatives of the folded P(t) below the leading order contribute only to the earlier derivative span. Multiplication by the common endpoint phases and shifting the consecutive residue labels are unitary/triangular operations, so the squared perpendicular derivative norm is exactly |P0|² H_(m,j). The Taylor coefficient c_j² divides this by (j!)². Multiplying by the continuous Hilbert pivot from 164 proves the stated C_(m,j).

## Determinant and telescoping product
Since sum_(j=0)^(m-1)(2j+1)=m², the product of shifts is asymptotic to eps^(m²) times the product of C_(m,j). In fact the product of discrete norms H_(m,j) is the Vandermonde square on {0,...,m-1}, namely prod_(j=0)^(m-1)(j!)². This follows because monic orthogonalization has determinant one, and the original evaluation matrix is the Vandermonde. Hence the entire derivative coefficient product c_j² simply equals |P0|^(2m); all discrete factorials cancel, leaving the Hilbert determinant:
  prod_j Delta_j ~ |P0|^(2m) eps^(m²) prod_(j=0)^(m-1) 1/[(2j+1)binom(2j,j)²].
This is an exact square-number exponent from a repeated finite cyclic symmetry with odd splitting modes, not an analogy by counting alone.

Roots: [Fer mat common carry split three-sector Pascal banks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-common-carry-split-three-sector-pascal-banks.md), [digit histogram power-triangle entropy budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/digit-histogram-power-triangle-entropy-budget.md), [affine orbit Frobenius Ferrers degree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-orbit-frobenius-rank-ferrers-degree.md). Peer integral Smith and p-local named-jet work shares the principle: determinant height telescopes while individual layer heights retain a much richer staircase. Here the result is precise over the real spectral perturbation, not an unproved all-prime arithmetic analogy.
