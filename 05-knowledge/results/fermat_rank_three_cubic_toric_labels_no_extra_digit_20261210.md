# Cubic rank-three descent needs no extra label digit

Consider the unramified polarized toric Kummer model at coefficient prime \(3\), with the fixed rank-three descent action and monodromy
\[
 G=1\oplus C,\qquad C=\begin{pmatrix}0&-1\\1&-1\end{pmatrix},\qquad
 N=n\oplus tJ,\qquad J=\begin{pmatrix}2&1\\1&2\end{pmatrix},
\]
where \(n,t\in\mathbf Z_3\) are nonzero. These are precisely the invariant nonsingular symmetric forms in the displayed integral basis: the two rational spectra are disjoint, and solving \(CJC^T=J\) on the two-dimensional block leaves the displayed one-dimensional space of forms. Set \(s=v_3(n)\), \(m=v_3(t)\), and \(a=\max(s,m+1)\), the largest Smith exponent of \(N\). Let \(X,X'\) be symmetric Frobenius parameters and \(\mathcal U\) their arithmetic label group, as in the [prime-order census](fermat_prime_order_toric_label_and_matcher_20261210.md).

**Theorem.** For every \(r\ge2\), if the two models match symplectically at precision \(R=a+r\), their classes in \(\mathcal U/3^r\mathcal U\) are equivalent under an exact integral isometry of \(N\) commuting with \(G\). Thus full label recovery has the split-case bound in this mixed cubic family. The lower mixed block of an actual finite matcher can still fail to lift, as in the earlier [explicit example](fermat_prime_order_toric_label_and_matcher_20261210.md#2-the-odd-linear-loss-can-occur-in-an-actual-finite-symplectic-matcher).

## 1. The block-diagonal matcher normalizes at full precision

Let \(P,D\) be the two left-hand blocks of a finite symplectic comparison, with \(P\) the upper one. The inertia equations give
\[
 PNP^T=N,\qquad ND=DN=0\pmod{3^R}.
\]
Thus \(D=0\bmod3^r\), and \(P\) is invertible mod 3. The top-left Frobenius equations give both
\[
 P-GPG^{-1}=0\bmod3^r,\qquad
 (G^{-1}PG-P)N=0\bmod3^R.
\]
The latter follows at full precision by multiplying the equation containing \(D\) by \(N\) and using \(GN=NG^{-T}\).

On the two mixed blocks, the adjoint action has order three and no rational invariant direction. For any such operator \(L\), \(L^2+L+1=0\) and \(3=-(L-1)(L+2)\). It follows that mixed blocks of \(P\) vanish modulo \(3^{r-1}\), and mixed blocks of \(PN\) vanish modulo \(3^{R-1}\). When computing the diagonal blocks of \(PNP^T\), the products involving these mixed blocks therefore vanish modulo \(3^R\), since \(r\ge2\).

On the two diagonal blocks of \(Y=PN\), the image of \(Y\mapsto G^{-1}YG^{-T}-Y\) is saturated: on the trivial block this is immediate, and on the cyclotomic diagonal block the coefficient module is \(I\otimes I\simeq T\oplus P_{\rm reg}\) by the prime-order tensor calculation, so the action minus one has torsion-free cokernel. Smith projection now gives exact invariant diagonal blocks \(Y_0\) with no change modulo \(3^R\). Therefore \(P_0=Y_0N^{-1}\) is an integral block-diagonal centralizer that agrees with the original diagonal blocks modulo \(3^r\); it preserves \(N\bmod3^R\) by the preceding quadratic bound. The usual inverse-square-root correction produces an exact commuting isometry with the same reductions modulo \(3^r\). Compose the finite comparison with the inverse of this exact block-diagonal action, also transporting one Frobenius label. We may now assume
\[
 P=\begin{pmatrix}P_{00}&U\\V&P_{11}\end{pmatrix},
 \quad P_{00}\equiv1,\quad P_{11}\equiv I\pmod{3^r}.
\]

## 2. The upper mixed block vanishes at the missing digit

The mixed inertia equation reduces to
\[
 t UJ+n V^T=0\pmod{3^R}.
\]
Indeed any difference between a normalized diagonal block and the identity is divisible by \(3^r\); the other factor in each such term is a mixed block of \(PN\) and is divisible by \(3^{R-1}\). The weighted Frobenius equation also gives \(n(C-I)V=0\bmod3^R\), after multiplication by \(C\). Write \(e=(1,1)^T\). The row \(e^T\) is the negative first row of \(C-I\), so \(nV^T e=0\bmod3^R\). Since \(Je=3e\), the inertia equation implies
\[
 Ue=0\bmod3^{R-m-1},
\]
hence modulo \(3^r\). But \(3^{1-r}U\bmod3\) is in the fixed row line for \(C\), spanned by \((1,1)\). Its pairing with \(e\) is twice its coordinate, a unit multiple. Consequently \(U=0\bmod3^r\).

The *lower* mixed block need not vanish: \(3^{1-r}V\bmod3\) lies in the fixed column line spanned by \((1,-1)^T\). We now show that this particular defect is invisible to all remaining label coordinates.

## 3. The lower block is invisible to the arithmetic labels

Assume \(Q\equiv1\bmod3\), since otherwise the label group is zero. The normalized finite comparison is upper triangular in the torus-by-period filtration modulo \(3^r\), because \(D=0\) there. Thus it acts on \(\mathcal U/3^r\mathcal U\) by \(X\mapsto PXP^T\), up to a symmetric Frobenius coboundary. Write \(x\) for the trivial diagonal parameter and \(y\) for the off-diagonal row of \(X\). Because \(U=0\bmod3^r\), the trivial diagonal parameter is unchanged. The mixed parameter changes by \(xV^T\), a multiple of \(3^{r-1}\) and hence zero in its order-three label group.

On the cyclotomic diagonal block, the change is \(Vy+y^TV^T\bmod3^r\); the quadratic term in \(V\) vanishes since \(2r-2\ge r\). Here the symmetric coefficient module is one regular module and a primitive invariant functional is
\[
 \ell\!\begin{pmatrix}a_0&b_0\\b_0&c_0\end{pmatrix}=2a_0-2b_0+2c_0
 =\operatorname{tr}\!\left(\operatorname{adj}(J)\begin{pmatrix}a_0&b_0\\b_0&c_0\end{pmatrix}\right).
\]
Since \(\operatorname{adj}(J)(1,-1)^T=3(1,-1)^T\), this functional on \(Vy+y^TV^T\) vanishes modulo \(3^r\). On a regular module, a vector divisible by \(3^{r-1}\) has zero unit label modulo \(3^r\) exactly when its augmentation vanishes modulo \(3^r\): evaluation of its group-ring coefficients at \(Q^{-1}\) and at 1 agree to that precision. The functional above is a unit times augmentation, so the cyclotomic label does not change either. Undo the exact initial normalization to finish.

When \(b=v_3(Q-1)>0\), the largest label exponent is \(b+1\), so take \(r=b+1\ge2\) for full recovery. The distinction from matcher lifting is structural. One mixed direction is forced to vanish by a shared inertia–Frobenius identity; the other can survive as a finite matcher but is killed by each arithmetic label. The result concerns cubic \(1\oplus I\) toric models, not larger mixed cyclotomic lattices or the analytic absolute shtuka itself.
