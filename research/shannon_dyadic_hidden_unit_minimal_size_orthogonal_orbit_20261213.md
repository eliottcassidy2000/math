# At the dyadic size floor, all hidden-unit candidates form one marked orthogonal orbit

The [ten-vertex mod-eight witness](https://github.com/eliottcassidy2000/math/commit/16c3db482095eba326f190293f038f718cf301b0) determines the first nontrivial dyadic minimum after modulus four. For the possible smaller floor at higher moduli, there is an exact structural reduction. Over F₂, at n=2^r with r≥2, all tournament matrices having normalized determinant 1+z^n form a single **free** conjugacy orbit of a quadratic-form stabilizer. This is a candidate classification for matching the transitive board modulo 2^r and hiding a unit at the degree floor. It does not assert that every candidate passes the stronger trace test, or that arbitrary-pair collisions reduce to this class without a separate lemma.

## Cyclic reconstruction from the transpose relation

Let e be the all-ones column, J=eeᵀ, and P(t)=det(tI+A) over F₂. The tournament relation Aᵀ=A+I+J and the rank-one determinant identity give
```
eᵀ(tI+A)^(-1)e = [P(t+1)+P(t)]/P(t).
```
If P(t)=(t+1)^n then the numerator is 1, since n is a power of two. Hence the moments μ_j=eᵀA^j e satisfy μ_j=0 for j<n−1 and μ_(n−1)=1. The square Hankel matrix (μ_(i+j)) for 0≤i,j<n is invertible: it has zeros before the anti-diagonal and ones on it. Consequently e,Ae,…,A^(n−1)e is a basis. In this basis A is fixed by its characteristic polynomial.

Moreover (Aᵀ)^i e=(A+I)^i e for i<n, since J kills every (A+I)^h e for h≤n−2 by the same moment vanishing. The Gram matrix of the cyclic basis under the ordinary dot product is therefore fixed: its (i,j) entry equals ∑_(h≤i) binom(i,h) μ_(h+j). In particular any two such tournament matrices are conjugate by the unique isometry sending one ordered cyclic basis to the other and fixing e.

Every tournament matrix has the same quadratic form q(x)=xᵀAx=∑_(i<j)x_i x_j. The conjugator also preserves q. Conversely every linear map preserving q and fixing e preserves its polar form (matrix I+J) and hence the ordinary dot product. Thus its conjugation preserves the tournament relation and the zero diagonal. The stabilizer of A in that group is trivial: a commuting map fixing e fixes every element of the cyclic basis. This proves the free-orbit classification.

## A concrete seed and its exact integer gap

Let U be the strict upper-triangular all-ones matrix over F₂, and Q=I+J, an orthogonal involution for even n. Take A₀=Q(U+I)Q. Its characteristic polynomial is (t+1)^n. For i≠j, with indices 0,…,n−1, its entry is U_ij+i+j+1 mod 2 because n(n−1)/2 is even. Its diagonal is zero, so this is a literal tournament: reverse the transitive arc for endpoints of the same parity and keep it for opposite parity.

For i<j<k, this weave has a directed triangle precisely when the outer endpoints have the same parity and the middle endpoint has the opposite parity. Write n=2m. There are m(m²−1)/3 such triples (sum over the number of positions between two outer endpoints of the same parity, for both parities). Thus its third integer power trace is m(m²−1), with exact 2-adic valuation r−1. This seed shows why the mod-two orbit does not yet give a hidden-unit witness at full precision: the reference weave itself misses by one bit already in the third trace. The stronger test can be posed entirely on the rationally specified finite quadratic-form stabilizer rather than on all tournament orientations.
