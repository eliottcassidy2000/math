# Exact U4 census for the square of a nondegenerate quadratic norm

Cycle 54/223. [Source 210](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000210-gowers-u4-polynomial-inverse) uses matrix ranks in its inverse theorem. The following is a direct all-size calculation for one quartic family, not a new inverse theorem.

Let p be odd, V=F_p^n, n≥2, and B any nondegenerate symmetric bilinear form. Put F(x)=B(x,x)^2 and ψ the nontrivial additive character of F_p. The fourth derivative is 8 times the pairing sum B(a,b)B(c,d)+B(a,c)B(b,d)+B(a,d)B(b,c), directly by expanding the four marked variables; 8 is invertible. Averaging over d gives zero except when

    T_(a,b)c = B(a,b)c + B(a,c)b + B(b,c)a = 0.

Thus U4(ψ∘F)^16 is exactly the probability of this equation over independent uniform a,b,c.

## Complete rank classification
If a=0 or b=0, T=0. If b=t a for t≠0, T=t(A I+2a B(a,·)) with A=B(a,a). When A=0 its rank is 1. When A≠0 it is invertible except in characteristic three, where its kernel is exactly the line through a (the eigenvalue along a is 3A). When a,b independent and s=B(a,b)=0, its rank is exactly 2, by independence of the two functionals. When independent and s≠0, any kernel vector lies in span(a,b), where the matrix is [[2s,B(b,b)],[A,2s]]. This has nullity one iff A B(b,b)=4s², otherwise zero. These cases exhaust the rank distribution.

## Exact formula in ordinary quadratic value counts
Let N=p^n, z=#{a≠0:B(a,a)=0}, u=N−1−z, Z=2N−1 (pairs having one zero). Independent orthogonal pairs number
`O=z(p^(n−1)−p)+u(p^(n−1)−1)`,
since isotropic a has every scalar multiple in its perpendicular hyperplane; nonisotropic a has only zero there. Put
`I=N²−Z−(p−1)(N−1)−O`,
the number of independent nonorthogonal pairs. Let E count the exceptional latter pairs with determinant 4s²−AB(b,b)=0. This number is itself explicit via norm-value counts:
`E=(p−1)Σ_(A∈F_p^*) N_B(A) (N_{a^⊥}(3/A)−[p=3])`,
where N_B(A) counts all vectors of norm A and the second norm count uses the perpendicular space of any a of norm A. Indeed A must be nonzero; write b=(s/A)a+w with w⊥a. The exceptional equation becomes B(w,w)=3s²/A. Scale w by s to count norm 3/A. Exclude w=0 when p=3, to ensure independence, and choose s in p−1 ways. The dimension and determinant square class of a^⊥ are n−1 and det(B)/A, so the norm counts depend only on A, not the choice of a. This follows by orthogonal decomposition; quadratic value counts can be obtained by diagonalizing, summing one-variable Gauss sums or simple convolution.

The exact result is

    U4^16 = [ZN + O p^(n−2) + z(p−1)p^(n−1)
             + u(p−1)p^[p=3] + pE + I−E] / N³.

The exponent [p=3] is one in characteristic 3 and zero otherwise. Thus the characteristic-3 rank register is an actual extra kernel, not a numerical echo of a cubic polynomial. The count retains the exceptional determinant dependence as well as the zero/orthogonal regimes.

## Direct finite audit
Enumerated all ordered triples for the identity dot product at p=3,5,n=1,2,3 and p=7,n=1,2. The formula agrees wherever n≥2; the one-dimensional case also gives direct calibration. Examples (successful triples numerator, denominator N³): p3,n2 249/729; p3,n3 2883/19683; p5,n2 1929/15625; p5,n3 68005/1953125; p7,n2 7057/117649. The number E at p3,n3 is 96, at p5,n3 1920. The actual fourth derivative average is this real nonnegative probability by character orthogonality.

## Three historic roots
- [October divisor reflection quadratic norm balls](https://github.com/eliottcassidy2000/math/commit/8649e1ee0f3875f8fed4117d94d349a36a182b4d): compare the actual norm value chart, not an artificial square index; here the perpendicular norm type determines exceptional pairs.
- [July Lefschetz–Gauss-sum Paley channel](https://github.com/eliottcassidy2000/math/commit/b8075fdd6071f47da63a8ec9abc778275f7c6db1): character orthogonality turns a phase into actual solution count. We use the elementary finite-field version, not a geometric Lefschetz theorem.
- [June mod-seven occupancy depth profile](https://github.com/eliottcassidy2000/math/commit/cfc8b921aa5b2966ee93e1f979b8ba1c5da9c3d0): rank profile rather than a single average controls the exact observable (here p^nullity).
Peer Neményi's trace-determinant trilinear calculation likewise retains actual contraction distributions. This is an explicit quartic family benchmark, not the general polynomial inverse theorem, a proof of Ramanujan or a claim about absolute shtuka.
