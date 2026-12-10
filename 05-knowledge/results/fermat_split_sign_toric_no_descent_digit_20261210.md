# A nonzero descent Smith exponent need not cost a recovery digit

We work in the [unramified toric Kummer model](fermat_nonsplit_toric_unramified_recovery_horizon_20261210.md) at coefficient prime two and odd residue cardinality \(Q\). Consider an involution that splits *integrally* into its sign lattices:
\[
G=\operatorname{diag}(I_u,-I_v),\qquad u,v>0.
\]
Let \(N=N_+\oplus N_-\) be the nonsingular symmetric monodromy matrix, and let \(a\) be its largest Smith exponent. The block decomposition of \(N\) follows from \(GNG^T=N\) over \(\mathbf Z_2\). No rank or uniformity assumption on the forms \(N_\pm\) is needed. The arithmetic class of a symmetric Frobenius parameter \(X\) is its class in
\[
\mathcal U=\operatorname{Sym}_{u+v}(\mathbf Z_2)/(QG(-)G^T-1)\operatorname{Sym}_{u+v}(\mathbf Z_2).
\]
The two diagonal blocks have modulus \(Q-1\); the rectangular mixed block has modulus \(Q+1\). Thus the splitting does not remove the mixed arithmetic labels.

**Theorem.** A finite symplectic comparison at precision \(R\ge a+\max(3,r+1)\) implies that the two unit labels in \(\mathcal U/2^r\mathcal U\) are congruent under an exact isometry of \(N\) commuting with \(G\). This is the split-case bound, even though the Smith exponent of \(Y\mapsto G^{-1} Y G^{-T}-Y\) is one: this map is zero on the diagonal blocks and multiplication by \(-2\) on both off-diagonal blocks. For every \(r\ge3\) there is a rank-three example attaining the bound.

## Block projection costs no monodromy precision

Write a finite symplectic intertwiner as \(M=\left(\begin{smallmatrix}P&B\\D&E\end{smallmatrix}\right)\) modulo \(2^R\). The inertia and Frobenius equations of the unramified model give
\[
PNP^T=N,\quad DN=ND=0,\quad (G^{-1}PG-P)N=0\pmod {2^R}.
\]
For clarity, \(PN=NE\) and \(EP^T-DB^T=I\) give the first identity. The top-left Frobenius equation gives \(PG-GP=X'DG\), and multiplication by \(N\) kills its right side because \(GN=NG^{-T}\).

Choose any integral lift of \(P\) and write \(P=P_0+L\), where \(P_0\) has just its two diagonal sign blocks and \(L\) just its off-diagonal sign blocks. The last equation says \(LN=0\bmod 2^{R-1}\), so \(L=0\bmod 2^{R-a-1}\). In particular \(P_0\equiv P\bmod 2^r\). Also \(D=0\bmod 2^{R-a}\), so \(P\), and hence \(P_0\), is invertible mod two. The diagonal block projection of \(PNP^T=N\bmod 2^R\) gives
\[
P_0 N P_0^T+LNL^T=N\pmod {2^R}.
\]
The mixed terms are off-diagonal and do not enter this equation. The quadratic remainder has valuation at least \((R-1)+(R-a-1)\ge R\). Hence \(P_0NP_0^T=N\bmod 2^R\) at the **original** precision. The linear commuting equation lost one digit; it costs nothing in the diagonal equation defining the isometry.

Let \(W=P_0NP_0^TN^{-1}\). Then \(W\equiv I\bmod 2^{R-a}\), it commutes with \(G\), and \(WN=NW^T\). The convergent binomial series \(C=W^{-1/2}\) is integral and \(C\equiv I\bmod 2^{R-a-1}\). For example the \(k\)-th coefficient has valuation at least \(-2k\), with the linear coefficient of valuation \(-1\) and the quadratic coefficient of valuation \(-3\); these bounds give convergence and the stated congruence for \(R-a\ge3\). It gives \(CWN C^T=N\), because \(CN=NC^T\) and \(C^2W=I\). Thus \(CP_0\) is an exact commuting isometry congruent to \(P\) modulo \(2^r\).

Modulo \(2^r\), the original comparison is upper triangular since \(D=0\). Its diagonal action is \(X\mapsto PXP^T\), and the upper unipotent block adds a coboundary in \((QG(-)G^T-1)\operatorname{Sym}\). Replacing the diagonal action by the reduction of \(CP_0\) proves the statement. When \(2^r\) kills \(\mathcal U\), this recovers the entire integral polarized type at the fixed \(N,G\), since any remaining coboundary is realized by an integral symmetric unipotent change of splitting.

## Sharp at rank three with a positive Smith exponent

Take \(G=\operatorname{diag}(1,1,-1)\), \(N=2^a I_3\), and odd \(Q\) with \(v_2(Q-1)=r\ge3\); for example \(Q=9\) at \(r=3\), or \(Q=3^{2^{r-2}}\) in general. Let \(X=J\oplus0\) and \(X'=(1+2^{r-1})J\oplus0\), where \(J\) has zeros on its diagonal and ones off diagonal. The matrix \(A=\operatorname{diag}(1+2^{r-1},1,1)\) commutes with \(G\), sends \(X\) to \(X'\) by congruence, and preserves \(N\bmod 2^{a+r}\) because \((1+2^{r-1})^2-1=2^r+2^{2r-2}\). Hence \(\operatorname{diag}(A,A^{-T})\) gives a comparison through level \(a+r\).

An integral commuting isometry must be block diagonal, and its plus block is in \(O_2(\mathbf Z_2)\). Write its columns as \((c,d)^T\) and \(\epsilon(-d,c)^T\), where \(\epsilon=\pm1\) and \(c^2+d^2=1\). To give a transform of \(J\) with zero diagonal modulo \(2^r\) requires \(2cd=0\bmod 2^r\), so the nonunit among \(c,d\) is divisible by \(2^{r-1}\). The transformed off-diagonal is then \(\epsilon(c^2-d^2)=\pm1\bmod 2^r\), not \(1+2^{r-1}\). These entries are genuine unit labels on the plus block, since \(Q-1\) kills exactly at depth \(r\). The theorem therefore gives first distinction at \(a+r+1\).

This answers the sharpness question raised by the [weighted Smith calculation](https://github.com/eliottcassidy2000/math/blob/569e22137775ca4147f87dd43ec8de94b07aa126/05-knowledge/results/toric_descent_smith_recovery_coefficient_order_20261210.md) in this family: one cannot read the nonlinear loss off the Smith exponent alone. The argument uses an integral sign splitting and does not settle nonsplit involution lattices or the cyclotomic example at three. This is a local toric model, not a construction in the analytic absolute shtuka chart.
