# Quadratic seam generators cut one entire layer of minor products

Circular pass 22, 000184. Pure determinantal polynomial geometry. Source: the principal-minor extension and certificate argument in minors.tex. This result changes the generator family; it does not claim an improvement in proof length or verifier complexity.

Let M be an s x s matrix of indeterminates over a field, D_I=det M[I,I], and let A_r be the linear span of products of at most r minors, including the empty minor 1. Define Boolean diagonal ideal generators Z_i=M_ii^2-M_ii and Z_b=ζ_b, a basis of the span of offdiagonal entries (on any linear matrix subspace containing all diagonal matrices). Add the quadratic seam generators Z_ib=M_ii ζ_b. All vanish on Boolean diagonal matrices. For block diagonal matrices these can be taken separately within each block, since an expansion never uses an off-block entry. Let J_r consist of sums of the enlarged generators times coefficients in A_r.

**Exact identity.** Every linear combination of products of at most r principal minors, vanishing on the Boolean diagonal cube, is in J_r for r>=2. In particular two factors require only two minor layers, rather than three in the unaugmented certificate. Along a matrix direction of rank <=b a coefficient has degree <=rb (two factors, three rank-one blocks: 6 instead of 9). All generators have degree <=2 on every affine line. Price: at most sR' extra quadratic generators, or the dimension of their span modulo the old generators if smaller; the improvement is not free.

Proof: write E_i(I)=D_I-M_ii D_(I-i) for i in I. Laplace expands E as a sum of ζ_b times one minor. Hence E and M_ii E belong to J_1, the latter using the new seam generator rather than multiplying the coefficient. Consequently M_ii D_I-D_(I+i) belongs to J_1 for all i: if i not in I use the same expansion; if i in I,
```
M_ii D_I-D_I=(M_ii-1)E_i(I)+(M_ii^2-M_ii)D_(I-i).
```
For i in J,
```
D_I D_J-D_(I+i)D_(J-i)
= D_I E_i(J)+D_(J-i)(M_ii D_I-D_(I+i)).
```
Both right terms lie in J_2. Inductively D_I D_J-D_(I union J) lies in J_2. For r factors merge two at a time, multiplying the discrepancy by at most r-2 further minors, so the total belongs to J_r. Modulo J_r each original product is replaced by its union minor. Restricted to Boolean diagonal matrices these minors are distinct squarefree monomials, independent over any field by Boolean Möbius inversion. The remaining linear combination vanishes, so all its coefficients are zero. QED.

**Sharp two-layer coefficient on the diagonal itself.** For s>=2, the polynomial D_{12}^2-D_{12} restricts to x1²x2²−x1x2. Every minor restricted to diagonal is squarefree, while every offdiagonal generator vanishes. If the certificate used A_1 coefficients, each term (x_i²−x_i)*squarefree coefficient could have exponent >=2 at at most one variable; it cannot produce x1²x2². Thus A_1 is impossible even with the additional seam generators. The result is polynomial, not an identity modulo a finite-field function ideal; over fields with >3 elements the same obstruction applies to equality as functions since degrees in each variable are <=3.

The extra generators are exactly a read of the named mixed direction: diagonal multiplication times offdiagonal defect. This is the companion of complementary Cauchy minors' cross-parity correlation, connected Smith banks' signed-cube simplex obstruction, and central gluing's oriented cocharacter. Gauss's all-round balanced mechanical register isolates the same general tradeoff (retain named extra information instead of expanding every other layer); the algebraic certificate here is not itself a rotation result.
