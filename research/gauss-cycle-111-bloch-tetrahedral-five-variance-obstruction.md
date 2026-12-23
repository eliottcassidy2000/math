# Rank-two Frobenius projection: a literal tetrahedral four-to-five variance obstruction

Cycle 126/223 · 000111 (manifest only; independent finite geometry). The exterior estimator in 110 has a basis-independent Cauchy floor per degree. When can one basis attain every floor? For a two-eigenvalue operator with a rank-two eigenprojection, the answer changes sharply after four coordinates, with the tetrahedron appearing literally rather than numerologically.

Let U=α I+β P be unitary, β≠0, P an orthogonal rank-two projection on C^d, d≥2 (α,α+β on unit circle). The degree-k second-moment term from 110 is M_k=Σ_{|S|=k}|det U_SS|². Its lower bound is |tr Λ^k U|²/binom(d,k); equality iff all order-k principal minors are equal. Degree one equality means all P_ii=2/d. On that first-degree-optimal face define the degree-two excess
 E_2=M_2−|tr Λ² U|²/binom(d,2).
For d≥4,
 E_2 ≥ |β|⁴ ·2(d−4)/(3 d²(d−1)).
At d=4 the floor is attained precisely by the regular tetrahedron of Bloch directions, modulo rotations/reflections and relabeling. For d>4 no frame can simultaneously attain both degree floors. At d=5 even this positive bound cannot be attained: there is an additional explicit excess at least |β|⁴·2/28125. For d=6,8,12,20 the baseline positive bound is attained by the octahedron, cube, icosahedron and dodecahedron respectively. Thus the Platonic examples optimize a real residual on the face, not an unsupported identification with Moore graphs or Fermat primes.

## Derivation from rank-two projection
Write P as Gram of d vectors in C², whose row frame is Parseval. On the equal-diagonal face the vectors are √(2/d) times unit vectors u_i. Their rank-one pure-state projectors have Bloch representation u_i u_i*=(I+n_i·σ)/2 where n_i is a unit vector in R³ and σ are Pauli matrices. The Parseval condition is exactly Σ n_i=0. Also |〈u_i,u_j〉|²=(1+n_i·n_j)/2 by multiplying these 2×2 projectors and taking trace. Consequently
 det P_{ij,ij}=(2/d²)(1−n_i·n_j),
whose average is 1/binom(d,2) because rank P=2 and tr Λ²P=1. On this face
 det U_{ij,ij}=α²+4αβ/d+β² det P_{ij,ij}.
Subtracting its average leaves β² times the centered P-minor. With M=Σ n_i n_i^T and Σ n_i=0, elementary sums give
 E_2=|β|⁴ · (2/d⁴)[tr M² −d²/(d−1)].
Since tr M=d, PSD Cauchy gives tr M²≥d²/3. This proves the bound, and equality iff M=(d/3)I, i.e. the balanced directions are a spherical 2-design. At d=4 that Gram has null direction 1 and all other eigenvalues 4/3; off-diagonal entries −1/3 force the regular tetrahedron. At d=6,8,12,20 the named directions satisfy the condition by irreducible rotational symmetry, and yield actual Parseval projections via their Bloch spinors. For d=3, equality in both degrees is attainable by Fourier-flat coordinates of the rank-one complement; for d=2, P=I. At d≤4 these constructions also attain all higher-degree Cauchy floors: for unitary U the complementary principal minor is its complementary conjugate times det U, by Jacobi's identity. At d>4 the first two degrees already obstruct all-floor attainment.

## Why five points are strictly worse
Suppose d=5 and let X=(n_i·n_j) be the 5×5 real Gram, with X1=0, diagonal1, rank≤3. Choose a real unit z⊥1 also in ker X. Set X0=(5/3)(I−J/5−zzᵀ), the constant-spectrum rank-three benchmark. Orthogonality in Frobenius inner product gives
 tr X²−25/3 = ||X−X0||_F² ≥ (25/9) Σ_i(z_i²−1/5)².
The right side cannot vanish: z_i²=1/5 for all i would require an equal number of plus and minus signs to sum to zero, impossible for five. Quantitatively choose ε_i∈{−1,1} with ε_i|z_i|=z_i. Then |Σ ε_i|≥1 while Σ ε_i|z_i|=0, so by Cauchy
 Σ_i(|z_i|−1/√5)²≥1/25.
Since |z_i|+1/√5≥1/√5, Σ(z_i²−1/5)²≥1/125. Thus tr X²≥25/3+1/45. Since tr X²=tr M², the extra E_2 is at least |β|⁴·2/28125, as claimed. This is not claimed the exact five-point optimum; the triangular bipyramid gives a concrete candidate tr M²=17/2. Nor is the stated excess claimed for bases outside the first-degree-optimal face, where a tradeoff remains to optimize. Compactness does imply strictly positive total gap globally from simultaneous Cauchy floors at d>4.

Historical roots: [two-tetrahedron Gram formula](https://github.com/eliottcassidy2000/math/commit/4a9d5d202c716e564b1fd15e7f576993fca5e526), [cyclic triple five-six-seven-eight Gram staircase](https://github.com/eliottcassidy2000/math/commit/b4dca9695795464a3ee4654fbb7084a5d58a2927), [rank-two Gram observer ellipses](https://github.com/eliottcassidy2000/math/commit/2edd08f0ed52b3511d038f04b3ee059f0f445044). This gives a real 4→5 threshold based on the rank-three real Bloch compression of two complex directions. It supports user's hidden tetrahedron perspective via a measurable exterior-gluing defect, not a proof of Pollock or Fermat.
