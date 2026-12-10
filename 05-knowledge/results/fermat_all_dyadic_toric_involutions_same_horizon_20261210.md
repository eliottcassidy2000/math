# Signed permutation toric descent preserves the dyadic recovery horizon

In the [polarized toric Kummer model](fermat_nonsplit_toric_unramified_recovery_horizon_20261210.md), work over \(\mathbf Z_2\) at an odd residue cardinality \(Q\). Let \(G^2=I\) be any integral torus descent action, not necessarily integrally split into eigenlattices. Let \(N\) be the fixed nonsingular symmetric inertia matrix, \(GNG^T=N\), \(a\) its largest Smith exponent, and \(X,X'\) two symmetric Frobenius parameters. The arithmetic unit group is
\[
\mathcal U=\operatorname{Sym}_g(\mathbf Z_2)/(QG(-)G^T-1)\operatorname{Sym}_g(\mathbf Z_2).
\]

**Theorem.** A finite symplectic comparison at \(R\ge a+\max(3,r+1)\) forces the two unit labels modulo \(2^r\mathcal U\) to lie in the same orbit under an exact integral isometry of \(N\) commuting with \(G\). This is the split horizon. Together with the [rank-three example](fermat_split_sign_toric_no_descent_digit_20261210.md), it is sharp uniformly for \(r\ge3\) in the involution class. In particular a mixed signed/permutation descent lattice introduces no further digit, even when its linear commuting equation loses one.

## 1. Normal form of the involution

Let \(k\) be the rank of \(G-I\) modulo two. Choose \(t_i\) for \(1\le i\le k\) such that \((G-I)t_i\) form a basis of that mod-two image. The pairs \(t_i,Gt_i\) are linearly independent mod two: applying \(G-I\) to a relation proves that the two coefficients in each pair coincide, and the original relation then forces them to vanish by independence of the differences. Thus their integral span \(T\) is a direct summand. It splits *equivariantly*: choose integral linear forms \(f_i\) with \(f_i(t_j)=\delta_{ij}\), \(f_i(Gt_j)=0\); then
\[
v\longmapsto\sum_i\bigl(f_i(v)t_i+f_i(Gv)Gt_i\bigr)
\]
is an equivariant retraction. Its kernel \(S\) has \(G-I=0\bmod2\), since the total rank modulo two was already accounted for by \(T\). On \(S\), \((I+G)/2\) is an integral idempotent, giving \(S=S_+\oplus S_-\) with \(G=\pm I\) there. We therefore use a basis in which \(G\) fixes signed coordinates and separately swaps unsigned pairs. The monodromy \(N\) need not split between \(S\) and \(T\).

## 2. The only residual error is a mixed block

For the upper left and lower left blocks \(P,D\) of a finite intertwiner the inertia and Frobenius equations give
\[
PNP^T=N,\qquad DN=ND=0,\qquad (G^{-1}PG-P)N=0\pmod {2^R}.
\]
In particular \(D=0\bmod 2^{R-a}\), and the symplectic identity implies \(P\) is invertible modulo two. Choose integral lifts. Put \(Y=PN\); the last equation says \(GYG^T=Y\bmod 2^R\). On the integral coordinate basis for matrices, \(Y\mapsto GYG^T\) is a signed permutation. On each two-element orbit choose one coordinate and enforce exact invariance on the other without a loss modulo \(2^R\). Positive fixed coordinates can be kept. Negative fixed coordinates, all in \(S_+\times S_-\) or \(S_-\times S_+\), have value \(0\bmod 2^{R-1}\); set them to zero.

This gives \(Y_0\) exactly invariant and \(K=Y-Y_0\) divisible by \(2^{R-1}\) and supported modulo \(2^R\) on the opposite-sign fixed pairs. Set \(P_0=Y_0N^{-1}\). It is integral, commutes with \(G\), and \(P-P_0=KN^{-1}\) is divisible by \(2^{R-a-1}\). In particular \(P_0\) is invertible. Its symmetric error \(E=P_0NP_0^T-N\) is exactly \(G\)-invariant. Expansion gives
\[
E=-K P_0^T-P_0K^T\pmod {2^R},
\]
since \(K N^{-1}K^T\) has valuation at least \(2R-a-2\ge R\). The right side is zero on \(T\times T\) because \(K\) has no \(T\) rows or columns. On \(S_+\times S_+\) and \(S_-\times S_-\) it is zero because the exactly commuting \(P_0\) has zero entries between opposite fixed sign blocks. On opposite fixed sign blocks \(E\) vanishes **exactly** by invariance and torsion-freeness. Thus \(E\bmod 2^R\) can be nonzero only on \(S\times T\) and its transpose. This support conclusion did not require \(N\) to be block diagonal.

## 3. Correcting the mixed block without dividing by two

Let \(W\) be the matrix with \(-E\) on \(S\times T\) and zero elsewhere. It is exactly invariant because both \(S,T\) are stable. Also \(W\) is divisible by \(2^{R-1}\) and
\[
W+W^T=-E\pmod {2^R}.
\]
Define \(P_1=P_0+W P_0^{-T}N^{-1}\). Both \(W P_0^{-T}\) and \(N\) are invariant for \(Y\mapsto GYG^T\), so their quotient \(W P_0^{-T}N^{-1}\) commutes with \(G\). It is divisible by \(2^{R-a-1}\). The linear change in \(P_1NP_1^T\) is \(W+W^T\); the quadratic term is again divisible by \(2^{2R-a-2}\). Thus \(P_1NP_1^T=N\bmod 2^R\).

Now the inverse-square-root correction of \(P_1NP_1^TN^{-1}\), as in the split-sign proof, gives an exact commuting isometry; it changes \(P_1\) only modulo \(2^{R-a-1}\). This is the same residue as the original \(P\) modulo \(2^r\). The original intertwiner is upper triangular modulo \(2^r\), so its symplectic diagonal acts by \(X\mapsto PXP^T\), while its unipotent part contributes a symmetric Frobenius coboundary. Replacing that diagonal by the exact commuting isometry proves the theorem. If \(2^r\) kills \(\mathcal U\) this detects the full integral polarized type at fixed \(N,G\).

The general point is that the loss in a linear descent projection is not necessarily a loss in the isometry problem. For involutions the monodromy error that survives to first order is a mixed block, in the image of \(W\mapsto W+W^T\) without dividing by two. Section 4 gives the higher-order signed-permutation extension; this still does not address the odd cyclotomic Smith example or identify an absolute shtuka. 

## 4. The same correction works for every signed permutation at two

**Extension.** The same recovery horizon holds for any signed permutation \(G\), of arbitrary finite order, not only for involutions. This extends the [all-negative-cycle case](https://github.com/eliottcassidy2000/math/blob/acc412c302861682edc2433c32f96de7977487ee/05-knowledge/results/toric_dyadic_negative_cycle_no_descent_loss_20261210.md).

Decompose the coordinates into stable signed cycles, of length \(d_i\) and sign \(\epsilon_i\). Here the approximate invariance of \(Y=PN\) is \(G^{-1}YG^{-T}=Y\bmod 2^R\); taking its inverse gives \(GYG^T=Y\bmod 2^R\). On any coordinate-pair orbit of positive product sign, retain one entry and propagate it exactly around the orbit, changing no entry modulo \(2^R\). On a negative product orbit all entries are divisible by \(2^{R-1}\), so set the whole orbit to zero. As above the result \(Y_0\) is exactly invariant and \(K=Y-Y_0\) is divisible by \(2^{R-1}\).

The key observation is that a negative-product orbit can occur between cycles \(i,j\) only if their rational spectra are disjoint. With \(L=\operatorname{lcm}(d_i,d_j)\), the orbit sign is \(\epsilon_i^{L/d_i}\epsilon_j^{L/d_j}\). If this is negative, a shared eigenvalue \(\lambda\) would have to satisfy both \(\lambda^L=\epsilon_i^{L/d_i}\) and \(\lambda^L=\epsilon_j^{L/d_j}\), a contradiction. This includes all mixed-sign cases. There is no negative product on a cycle paired with itself, since the action on matrices uses ordered coordinate pairs.

The blocks of \(P_0=Y_0N^{-1}\) are exact intertwiners between the corresponding cyclic summands, so \((P_0)_{ij}=0\) for each pair of cycles with a negative-product orbit, by spectral disjointness. Therefore
\[
(KP_0^T)_{ii}=\sum_j K_{ij}(P_0)_{ij}^T=0\pmod {2^R}
\]
for every cycle \(i\), and the same is true of the transpose. It follows that \(E=P_0NP_0^T-N\bmod 2^R\) has zero diagonal cycle blocks. There is no need for the negative orbit pairs to form cliques, and \(N\) need not be diagonal in the cycle decomposition.

Order the cycles, put \(W_{ij}=-E_{ij}\) on the strict upper cycle blocks and zero on all the others, and use the same \(P_1=P_0+W P_0^{-T}N^{-1}\). Block selection preserves exact invariance, and \(W+W^T=-E\bmod 2^R\), so the correction and the final square root give the original bound. Thus the full signed-permutation case costs no more precision than the split case even when the linear Smith exponent is one. Arbitrary descent representations that do not admit a signed-permutation basis are outside this extension, except that the integral normal form above covers every involution.
