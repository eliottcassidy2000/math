# Dirichlet GRH as signed forests of phase-marked tournaments

This is an exact translation into tournament data, not a new arithmetic bound. It retains real weights, unit complex gains, and a marked ground; unweighted orientations and two-point reads demonstrably cannot replace them.

## Prime-side inputs and the all-order criterion

For a primitive Dirichlet character χ use the entire completed function ξχ, multiplying the conductor-one completion by s(s−1). Write F(z)=ξχ'/ξχ(Φ(z)), with Φ(z)=1/2+(1+z)/(1−z). It is analytic near z=0; there Φ(0)=3/2. All Taylor coefficients f_k of its germ come from the absolutely convergent Euler logarithmic derivative −∑ Λ(j)χ(j)j^−s, the conductor and gamma derivatives, and the two explicit conductor-one correction terms. Thus this construction uses neither zero locations nor values in an unknown continuation region as input. Put a_0=Re f_0, a_k=f_k/2 for k>0, and a_{−k}=conjugate(a_k). On vertices 0,…,n−1 put Q_n(i,j)=a_{j−i}.

**Dirichlet GRH for χ is equivalent to Q_n being positive semidefinite for every n.** For the forward direction take a zero-free line point s_* with Re s_*=1/2. The conjugate reflection functional equation gives Re(ξχ'/ξχ)(s_*)=0. Hadamard's order-one factorization gives an absolutely convergent difference of logarithmic derivatives at s and s_*. On GRH every Re(1/(s_*−ρ))=0, so
\[
\operatorname{Re}\frac{\xi_\chi'}{\xi_\chi}(s)
=\sum_\rho\frac{\operatorname{Re}s-1/2}{|s-\rho|^2}\ge0
\qquad(\operatorname{Re}s>1/2).
\]
Fourier integration of Re F(re^{iθ}) against square moduli of polynomials gives Q_n≥0 on letting r↑1 (choose signs in the polynomial consistently with Q_n(i,j)=a_{j−i}). For the converse the two-coordinate minors imply |a_k|≤a_0. The germ thus gives a holomorphic power series on the disk. The geometric vectors (1,z,…,z^{n−1}) in Q_n, after n→∞, give \((1-|z|^2)^{-1}\operatorname{Re}F(z)\ge0\). By meromorphic uniqueness, a right-half-plane zero of ξχ would give a logarithmic derivative pole on this disk, impossible. The functional equation reflects left-half-plane zeros. This equivalence is compatible with, but does not invoke the conclusions of, the [archived Pascal no-escape route](https://github.com/eliottcassidy2000/math/blob/6fb6a619b4d6b4016ba19434f20adef862998f47/05-knowledge/results/grh_pascal_source_sink_no_escape_all_orders_20261209.md).

## The tournament polynomial

For any Hermitian Q on n labeled vertices orient every pair by the label order (or choose any tournament orientation). Give an arc i→j a nonnegative weight w=|Q_ij| and unit gain g=−Q_ij/w when w>0. A missing interaction is weight zero. Reversing the carrier arc inverts its gain and changes nothing. Mark the ground debit at i by d_i=Q_ii−∑_{j≠i}|Q_ij|. Then
\[
Q+tI=\sum_{i\to j}w_{ij}(e_i-\overline{g_{ij}}e_j)(e_i-\overline{g_{ij}}e_j)^*
+\sum_i(t+d_i)e_i e_i^*.
\]
This version of the [Forman–Kenyon line-bundle forest expansion](https://arxiv.org/abs/1001.4028) is adapted to arbitrary signed ground debits. Sum over spanning edge sets P of the carrier whose components are trees (singletons allowed) or unicyclic components:
\[
\det(Q+tI)=
\sum_P
\left(\prod_{e\in P}w_e\right)
\left(\prod_{\substack{K\text{ tree}\\\text{in }P}}
\left(|K|t+\sum_{i\in K}d_i\right)\right)
\left(\prod_{\substack{C\text{ unique cycle}\\\text{in a component of }P}}
|1-\operatorname{hol}(C)|^2\right).
\]
The proof is Cauchy–Binet applied to the displayed incidence columns together with all grounding columns, with diagonal coefficients w or t+d. A nonzero determinant term uses exactly the number of vertices worth of columns in each component. For a component this means a tree plus one ground, or a unicycle with none. Leaf removal uses entries of modulus one. It gives squared minor 1 for the rooted tree and \(|1-\operatorname{hol}(C)|^2\) for the unicycle. Sum over the root choice on each tree to obtain its factor. Ground terms may be signed, but all edge and cycle factors are nonnegative.

A Hermitian Q is PSD iff **every coefficient** of this one polynomial is nonnegative. Necessity follows from the product over its eigenvalues. Conversely the leading coefficient is 1, so nonnegative coefficients prohibit any positive real root t; any negative eigenvalue would give one. Applied to the matrices Q_n above, this is a graph-only list of exact inequalities on representations built from prime powers. The unresolved *arithmetic* step for a fresh proof is proving the required sign of these weighted sums for the actual coefficients at every order, not proving the algebraic translation. In particular, positive cycle weights do not cancel the negative ground debit automatically.

## A minimal Toeplitz phase register

When all lags up to n−1 are nonzero, put g_k=−a_k/|a_k|. Diagonal unitary changes of frame leave closed-walk gains invariant. Choose the n−2 marked triangles (0,k,k+1), 1≤k≤n−2. Their gains c_k=g_k g_1/g_{k+1} determine every other cycle via recurrence: prescribe g_1 by gauge, then g_{k+1}=g_k g_1/c_k. The resulting ambiguity g_k→u^k g_k is exactly a linear-phase diagonal gauge, because any gauge carrying a nonzero Toeplitz lag-one family to another Toeplitz family must have constant successive gauge ratio. In fact the c_k can be specified arbitrarily, so this register is an independent (n−2)-torus. For a sparse support instead retain one cycle gain per non-tree edge of a spanning forest; the statement about exactly n−2 parameters assumes the stated full lag support.

Two-point data cannot replace this register even for Toeplitz matrices: take n=3, a_0=1 and a_1=3/4, with a_2=±3/4. All 2×2 principal minors equal 7/16. The two determinants are respectively 5/32 and −49/32. Thus magnitudes and local Gram tests agree strictly, but one phase-marked triangle changes the global verdict. More generally the determinant in size three is \(1-3r^2+2r^3\cos\theta\) when the three off-diagonal magnitudes are r. The sharp threshold at which the magnitude-only test works for all such phases is r=1/2 (the worst matrix has all off-diagonal entries −r).

## Transfer notes

- [Moore slot gluing](https://github.com/eliottcassidy2000/math/blob/6fb6a619b4d6b4016ba19434f20adef862998f47/05-knowledge/results/fano_board_45bit_bott_moore_slots_20261204/README.md) uses the same star normalization to expose triangular holonomy, but its matrices require a common invariant simplex. This scalar U(1) test neither gives that common simplex nor implies Moore-57.
- [Fraction-game quotients](https://github.com/eliottcassidy2000/math/blob/6fb6a619b4d6b4016ba19434f20adef862998f47/05-knowledge/results/nim39_fraction_dynamics_20261210/FRACTIONS.md) retain signed cycle type after forgetting states. Here the group-valued version proves concretely why forgetting cycle phase loses the sign verdict.
- [Tricuspidal reciprocal-cubic probe](https://github.com/eliottcassidy2000/math/blob/6fb6a619b4d6b4016ba19434f20adef862998f47/04-computation/jc2_tricuspidal_reciprocal_cubic_toric_extension_thm3851.py) distinguishes local characters from their shared linear relation. The explicit analogue here is c_k=g_k g_1/g_{k+1}: they are independent, but arbitrary additional triangles are constrained products, not additional readings.

## Exact bridge to the residue triangle-energy encoding

[Euler's residue-shore representation](https://github.com/eliottcassidy2000/translations/blob/main/dirichlet-grh/triangle-circulation.md) uses the functions S_χ(X), obtained by finite Fourier transform of the residue triangle data with the total-mass track, after adding the prime powers (or starting directly with von Mangoldt weights). Here S_χ(X)=Σ_{j≤X}Λ(j)χ(j)(1−j/X). There is a direct transport of the actual observations, not just a logical equivalence of the final conjectures.

For Re s>1 its Mellin integral is
\[
\frac{L'}{L}(s,\chi)=-s(s+1)\int_1^\infty S_\chi(X)X^{-s-1}\,dX .
\]
Let \(\ell_j(u)=[z^j]\exp(-uz/(1-z))\), the Laguerre polynomials of index −1. Then the kth Taylor coefficient of the Euler part of F in the first section is
\[
-\sum_{j=0}^k p_j\int_1^\infty
 S_\chi(X)X^{-5/2}\ell_{k-j}(2\log X)\,dX,\qquad
p_0=15/4,\quad p_j=4(j+1)\ (j\ge1).
\]
Indeed Φ(z)=3/2+2z/(1−z) and Φ(z)(Φ(z)+1)=(15+2z−z²)/(4(1−z)²). Differentiation under the integral holds on a fixed sufficiently small z-disk where Re Φ(z)>1, since S_χ(X)=O(X log X). Add the known archimedean and conductor-one terms for the complete germ. Conversely the full Euler germ determines its Mellin transform on Re s>1 by analytic uniqueness, hence S_χ by Mellin uniqueness (it is continuous). This reverse statement uses the full complex germ, not just its real constant and not just a finite register or the already squared scalar triangle energy. One can carry the imaginary constant in one extra mark. No quantitative finite-order inverse or arithmetic estimate is inferred.

## Sharpening: one constant-coefficient forest sign per order

Under Dirichlet GRH the Toeplitz matrices here are in fact **strictly** positive definite. If \(\rho=1/2+i\gamma\), the term in the displayed zero sum becomes
\[
\frac{1}{1+\gamma^2}
\frac{1-|z|^2}{|z-\omega_\gamma|^2},
\qquad
\omega_\gamma=\frac{i\gamma-1}{i\gamma+1}.
\]
This is the Poisson kernel of a positive boundary atom of mass \((1+\gamma^2)^{-1}\), counted with multiplicity. The masses sum absolutely, and the completed Dirichlet function has infinitely many distinct zeros. Its resulting Toeplitz form is the integral of the squared modulus of a polynomial against this infinite-support positive measure (conjugate labels as appropriate). A nonzero polynomial cannot vanish on the support. Conversely, strict positivity of the nested leading determinants \(\det Q_n\) implies positive definiteness by Sylvester's criterion, hence GRH by the earlier argument.

Thus the exact graph target can be reduced from all coefficients to **one strictly positive signed sum per order**, obtained by setting t=0 in the forest expansion. For general arbitrary Hermitian families one must not make that reduction with weak signs or without nesting and strictness. Here the needed strictness comes from the infinite zero support, not from the carrier graph.
