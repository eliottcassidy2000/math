# A trace cancellation removes the truncated loss in a mixed cyclotomic family

Let \(p\) be odd, and consider the polarized unramified toric model with an order-\(p\) descent lattice \(L=T^u\oplus I^v\), where \(T=\mathbf Z_p\) is trivial and \(I=\mathbf Z_p[\zeta_p]\) is cyclotomic; there are no regular summands in \(L\). Write \(L_C=I^v\), \(\pi=\zeta_p-1\), and \(N=N_T\oplus N_C\) for the fixed invariant nonsingular symmetric monodromy map \(L^\vee\to L\). The block decomposition follows from rational spectral disjointness. Let \(a\ge1\) be the largest Smith exponent of \(N\). Suppose
\[
   p^{a-1}\pi L_C\ \subseteq\ N_C(L_C^\vee).
   \tag{*}
\]

**Theorem.** Under \((*)\), at every \(r\ge2\), a symplectic match at the split precision \(R=a+r\) forces equivalence of the unit labels modulo \(p^r\mathcal U\) under an exact commuting isometry of \(N\). Thus multiple cyclotomic summands need not give the [truncated loss](fermat_truncated_odd_toric_recovery_sharp_two_cyclotomic_20261210.md). For \(p=3\), this includes every orthogonal sum of invariant symmetric rank-two cyclotomic forms, with unrelated Smith depths and any nonsingular \(N_T\). Indeed a rank-one cyclotomic symmetric form has image exponent \(h_i\) odd, by the [trace-dual calculation](fermat_rank_three_cubic_toric_labels_no_extra_digit_20261210.md#4-the-proof-works-at-every-odd-prime-with-one-cyclotomic-summand). Since \(h_i\le2a\), it is at most \(2a-1\), which is precisely the inclusion \((*)\) on that summand. Here we do not assume a diagonalization, only the inclusion.

## 1. Normalization and the small support of the lower block

Let \(G\) denote the descent matrix and \(P,D\) the left-hand blocks of a finite intertwiner. Its defining equations give
\[
 PNP^T=N,\qquad DN=ND=0,\qquad P-GPG^{-1}=X'D,\qquad
 (G^{-1}PG-P)N=0\pmod {p^R}.
\]
The third equation uses the lower-left Frobenius equation \(QDG=G^{-T}D\) to eliminate \(Q\) from the upper-left equation. In particular \(D=0\bmod p^r\). On the mixed blocks the commuting operator has no rational invariants, and \(p\) kills its cokernel. Hence the mixed blocks of \(P\) are divisible by \(p^{r-1}\), and those of \(PN\) by \(p^{R-1}\). On the diagonal blocks the weighted operator has saturated image: the cyclotomic coefficient block is a sum of trivial and regular modules by \(I\otimes I=T\oplus P_{\rm reg}^{p-2}\), and the other block is trivial. Project the diagonal blocks of \(PN\) into the exact invariants without losing precision. The quadratic mixed corrections to the diagonal of \(PNP^T\) vanish mod \(p^R\), since \(r\ge2\). The same inverse-square-root correction as in the one-summand argument then produces an exact isometry matching the diagonal blocks of \(P\bmod p^r\). Compose with its inverse, so we may assume the diagonal blocks of \(P\) are identity modulo \(p^r\).

Write \(U,V\) for the upper and lower mixed blocks of this normalized \(P\). The off-diagonal inertia equation is \(UN_C+N_TV^T=0\bmod p^R\); replacing the normalized diagonal blocks by identities is legitimate because the other factors are mixed blocks of \(PN\), divisible by \(p^{R-1}\). The weighted Frobenius equation for \(V\), after transpose, gives
\[
 U N_C(G_C^T-1)=0\bmod p^R.
\]
Its tested image is \(\pi N_C(L_C^\vee)\), which contains \(p^{a-1}\pi^2 L_C\) by \((*)\). Since \(p-1\ge2\), it contains \(p^a L_C\). Therefore \(U=0\bmod p^r\).

Now write \(D_r=D/p^r\bmod p\). It is symmetric: \(P^T D\) is symmetric and \(P=I\bmod p\). The equation \(DN=0\bmod p^R\) and \((*)\) imply \(D_r\pi L_C=0\). Let \(\lambda=e^T\) be a fixed nonzero covector on \(I\bmod p\) killing \(\pi I\), and choose the same basis on every cyclotomic copy. The trivial block of \(D_r\) is a symmetric matrix \(D_T\); its mixed lower block on copy \(i\) is \(e d_i\), for a row \(d_i\); its block on \(i,j\) within the cyclotomic sector is \(B_{ij}e\lambda\), with \(B=B^T\). Put \(d=(d_i)_i\).

## 2. Frobenius forces the would-be alternating label to vanish

We may assume \(Q\equiv1\bmod p\), otherwise all labels vanish. Over \(\mathbf F_p\) set
\[
 Y_i=\lambda X'_{iT},\qquad S_{ij}=\lambda X'_{ij}e,
\]
where \(i,j\) are cyclotomic copies. Thus \(S=S^T\). The same \(Y,S\) result if \(X'\) is replaced by \(X\), because the normalized matcher has torus block identity modulo \(p\), so \(X'-X\bmod p\) is a Frobenius coboundary, killed by the fixed covector evaluations.

Take the ordinary trace of each \((i,j)\) block of \(P-GPG^{-1}=X'D\). The left trace is zero since the cyclotomic matrix on each copy is the same. On the right divide by \(p^r\) and reduce mod \(p\). This gives
\[
       Yd^T+S B=0. \tag{1}
\]
The lower mixed block \(V/p^{r-1}\bmod p\) has on copy \(i\) the form \(v_0\beta_i\), where \(v_0\) spans the fixed column line on \(I\bmod p\). From the same Frobenius equation, now on the \((i,T)\) block, divide by \(p^r\) after applying \(\lambda\). The result is
\[
       \kappa \beta=Y D_T+S d,\qquad
       \kappa=\lambda((1-G_I)\widetilde v_0/p)\bmod p\ne0,
       \tag{2}
\]
using an integral lift \(\widetilde v_0\). The expression is independent of the lift because \(\lambda(1-G_I)=0\bmod p\). It is nonzero because \(1-G_I\) has a single Smith factor \(p\) and all other factors units: a zero value would lift the nonzero fixed vector to a kernel vector modulo \(p^2\) not divisible by \(p\), impossible by those Smith factors. Since \(a\ge1\), using Frobenius at \(p^{r+1}\) is legitimate.

Equations (1) and (2) show the required symmetry:
\[
 \kappa\beta Y^T=Y D_T Y^T+S dY^T
               =Y D_T Y^T-S B S,
\]
which is symmetric. This uses the actual lower-left symplectic block, not a choice of a rational projection.

## 3. How the two detectors recover all labels

Modulo \(p^r\) the normalized comparison acts by congruence under \(P\), up to a coboundary. Its trivial block is unchanged because \(U=0\), and its mixed-label change is a \(p^{r-1}\)-multiple, zero in the order-\(p\) cyclotomic labels. In the cyclotomic sector, all changes are first-order at \(p^{r-1}\); after factoring that out their terms have one factor \(v_0\) and one vector in \(I\bmod p\). The cyclic norm is zero on every such term, since \(v_0\) is fixed and \(I\) has norm zero. On any regular summand this detects zero augmentation, hence zero in the label at depth \(r\). On the symmetric diagonal blocks these are all the summands.

For the cross block \(I\otimes I=T\oplus P_{\rm reg}^{p-2}\), one must also check its single trivial coordinate. Choose the invariant unimodular alternating pairing \(\omega\) on \(I\) used in the [two-summand obstruction](fermat_truncated_odd_toric_recovery_sharp_two_cyclotomic_20261210.md#1-two-cyclotomic-summands-admit-unimodular-symmetric-monodromy). Modulo \(p\), \(\omega(v_0,z)\) is a nonzero multiple of \(\lambda z\). On the kernel of the mod-\(p\) norm, evaluation by \(\omega\) detects the trivial coinvariant: it annihilates the regular augmentation ideals, and is nonzero on some \(v_0\otimes z\) of norm zero. Acting on the first-order \((i,j)\) change gives a nonzero scalar multiple of \((\beta Y^T-Y\beta^T)_{ij}\), which is zero by the symmetry above. Thus the trivial coordinate is also unchanged. For all these statements it suffices to detect the coinvariant modulo \(p\) on a vector already multiplied by \(p^{r-1}\), because \(Q=1\bmod p\). Undoing the initial normalization proves the claim.

The result is a sufficient image condition, not a converse. In particular the unimodular example at \(a=0\) remains outside it; non-unimodular Hermitian forms not satisfying \((*)\), and mixed lattices with regular summands, are not resolved by this argument.
