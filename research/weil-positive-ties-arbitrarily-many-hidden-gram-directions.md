# Signed lifts can miss arbitrarily many jointly necessary Gram directions

The [corank-one shortcut](https://github.com/eliottcassidy2000/math/blob/8c322c93f32b5a95517a639b1f714417f23ea977/research/erdos-positive-tie-corank-one-circuit-test.md) is valid, and the [corank-two counterexamples](https://github.com/eliottcassidy2000/math/blob/c4e1b0bebc91be3f33cb59dcede04136fc4d7c23/research/weil-positive-tie-corank-two-no-signed-lift-witness.md) show why a two-dimensional determinant test is needed. The rank-two phenomenon is not a universal bound: **for every k≥2, there is a positive dyadic record with corank-k exposure in which all signed lifts pass and every nonzero feasible kernel block has rank exactly k**. Thus it is not enough to test mixtures of any fixed number of directions.

## Build paired rows with several skew tests

Let e_i be the k-dimensional coordinate vectors. Form a frame of rows rᵀ from the vectors e_i and e_i+e_j,e_i−e_j for i<j, taking both signs of every vector. Its Gram sum is (4k−2)I. For each elementary skew rotation J_a=E_ij−E_ji, use one full copy of this frame. Let R be the stack of all rows and Y the stack of rᵀJ_a in the corresponding frames. There are n=k³(k−1) rows. We have RᵀR=g I for a positive integer g, and T=RᵀY skew, since each frame is tight. In the kernel coordinate space K=ℝⁿ let L=im R and put
```
J = (Y Rᵀ−R Yᵀ)/g − R T Rᵀ/g²,
M = −P_(L⊥)+J.
```
The matrix J is skew and JR=Y: multiply the expression by R and use YᵀR=−T. Therefore −sym M=P_(L⊥). Every vector in L is odd under reversal of the paired frame rows, and Y is odd under the same reversal.

Use n+1 ties on K⊕ℝh in the [circuit coordinates](https://github.com/eliottcassidy2000/math/blob/da521f6e94b4e69e42dd62b9025615dc8bf86497/research/shannon-space-reason-optimal-positive-tie-circuit-and-exposure.md): for i≤n take z_i=e_i, k_i=M e_i, and at i=n+1 take z_i=Σe_i, k_i=0. The two displacements at tie i are h+k_i±z_i. They have a common nonzero projected line in the intended rank-one drawing. Their unique exposing matrix is −sym M, as before. All entries are rational; scale the displacements by a common denominator, embed the zero-sum coordinates using rational differences on n+2 distinct line positions, then add a common strictly positive dyadic subject list after a sufficiently small power-of-two shrink. This gives legal dyadic lists of full support. For instance assign original scalar positions 0,1,…,n+1, use h=b₁−b₀ and e_i=b_(i+1)−(i+1)b₁+i b₀ in the zero-sum space. All three lists in a tie are distinct and can use distinct representatives.

## The surviving PSD cone is a single full-rank ray

A feasible Gram kernel block A is supported on L by the semidefinite exposure, so A=R S Rᵀ with S symmetric PSD. Its cross column is x=−diag(AM). Since A kills the L-orthogonal projector and RᵀJ=−Yᵀ, the diagonal entries, up to sign, are the rᵀ S J_a r of the respective frame. These entries are even under reversing a row pair. The PSD extension requires x∈im A⊆L, which is odd there; hence x=0. Conversely if x=0 the block extends by any positive h diagonal.

The vanishing of those quadratic evaluations on e_i and e_i±e_j says precisely sym(SJ_a)=0 for each a, or SJ_a=J_aS. A real symmetric matrix commuting with all elementary rotations is scalar: each rotation forces its selected 2×2 restriction to be scalar and the off-plane couplings to vanish. Thus the feasible A are exactly the nonnegative multiples of R Rᵀ. Every nonzero one has rank k, and one really exists.

## Why every signed-lift check passes

As in the [small counterexample](https://github.com/eliottcassidy2000/math/blob/c4e1b0bebc91be3f33cb59dcede04136fc4d7c23/research/weil-positive-tie-corank-two-no-signed-lift-witness.md), the checks reduce to the principal and ones-bordered principal minors of M, plus the two immediate choices using the coordinate basis. Here is a uniform proof that none vanishes.

If M_SS has a kernel vector, extend it by zeros to u∈ℝⁿ supported on S. Its quadratic value for M is −||P_(L⊥)u||²=0, so u=Rv. Then (M u)_i=(Yv)_i=0 at every coordinate where u_i≠0. In frame a this means rᵀJ_a v=0 whenever rᵀv≠0. Pick a coordinate j with v_j≠0. The e_i tests show (J_a v)_i=0 whenever v_i≠0; for v_i=0 the e_i+e_j test forces (J_a v)_i=0 as well. Thus J_a v=0 for all a, and v=0. For a bordered principal kernel the same quadratic argument applies, because the extra equation is Σ_(i∈S)u_i=0. Now (Yv)_i is one constant on S. Some active pair has both indices in S and opposite Y-values, forcing that constant to be zero. The principal-minor argument finishes it.

The paired rails are doing the job that an unmarked parity read cannot: [Gilbreath's named difference masks](https://github.com/eliottcassidy2000/math/blob/18144a3df1122969c6bed271c494d94cfd7584df/research/erdos-gilbreath-one-bit-apex-inner-product-budget.md) distinguish an even readout from the comparison retaining the addresses; the [Hoffman–Singleton grid](https://github.com/eliottcassidy2000/math/blob/b7e06b7ad32ce253f01b6e2b7550817cffe40576/research/weil-moore-two-hoffman-singleton-shores-spectral-grid.md) likewise separates paired spectra and uncoupled directions; and the [cyclic-only register](https://github.com/eliottcassidy2000/math/blob/c36a6e37fc41ba9f2873af1ab41df801728990e5/research/weil-directed-incidence-cyclic-only-ordinary-automorphism-step.md) illustrates how several simple local compatibility checks leave exactly the intended commuting maps. This is a general comparison-record obstruction, not a claim that such a record is realized at Moore depth six.
