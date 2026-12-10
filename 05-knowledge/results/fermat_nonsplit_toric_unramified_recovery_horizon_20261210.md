# Unramified toric descent preserves the recovery horizon in prime-to-p degree

Let $K$ have finite residue field of size $Q$ and residue characteristic different from the coefficient prime $p$. Consider the polarized toric Kummer model from the [split recovery theorem](fermat_higher_rank_toric_tate_recovery_horizon_20261210.md), now with a fixed finite unramified descent action. In dual bases let $G\in\mathrm{GL}_g(\mathbf Z_p)$ be the finite-order part of Frobenius on the torus, let $H=G^{-T}$ act on the quotient lattice, and suppose $G$ has order $e$ prime to $p$. Write
$$
\rho(I_0)=\begin{pmatrix}I&N\\0&I\end{pmatrix},\qquad
\rho(F)=\begin{pmatrix}QG&XH\\0&H\end{pmatrix},
$$
where $I_0$ is a tame pro-$p$ inertia generator, $F$ is arithmetic Frobenius, $N$ is nonsingular symmetric, $GNG^T=N$, and $X$ is symmetric. On the original totally toric side these are the standard torus/period coordinates after unramified descent; the result below can equally be read as a theorem about these explicit linear models. Let $a$ be the largest Smith exponent of $N$.

On $\mathcal S=\operatorname{Sym}_g(\mathbf Z_p)$ put $\mathcal F(X)=QG X G^T$. The arithmetic extension label at fixed marked $N$ is the class of $X$ in
$$\mathcal U=\mathcal S/(\mathcal F-1)\mathcal S.$$
Indeed changing the splitting by a symmetric unipotent matrix changes the Frobenius cocycle by this coboundary and leaves inertia unchanged. The group is finite: the eigenvalues of $\mathcal F$ are $Q$ times roots of unity, none equal to one. Let $b$ be the exponent with $p^b\mathcal U=0$, equivalently the largest Smith exponent of $\mathcal F-1$.

**Theorem.** For two models with the same marked $N,G$, a symplectic match at precision $R\ge a+r$, for $p$ odd and $r\ge1$, forces the arithmetic labels to match modulo $p^r$ under a single matrix in
$$\{P\in\mathrm{GL}_g(\mathbf Z_p):PG=GP,\ PNP^T=N\}.$$
At $p=2$ a sufficient precision is $R\ge a+\max(3,r+1)$. Taking $r=b$ if $b>0$ detects the entire integral polarized isomorphism class at fixed marked $N,G$; if $b=0$ there is no arithmetic label. Thus the split recovery loss survives descent with no extra penalty when $e$ is prime to $p$.

## Averaging without losing monodromy precision

Let $\left(\begin{smallmatrix}P&B\\D&E\end{smallmatrix}\right)$ be a symplectic intertwiner modulo $p^R$, from $X$ to $X'$. At inertia it gives $DN=ND=0$ and $PN=NE$. The symplectic identity $EP^T-DB^T=I$ gives $PNP^T=N\bmod p^R$. Also $D$ vanishes modulo $p^{R-a}$, so $P$ is invertible mod $p$.

At Frobenius the top-left and lower-left equations give $PG-GP=X'DG$ after cancellation of $Q$. Multiplying by $N$ kills the right side, because $GN=NH$ and $DN=0$. Therefore
$$(G^{-1}PG-P)N=0\bmod p^R.$$
This relation holds for every conjugate of $P$ by a power of $G$, since $GN=NH$. Consequently the average over those $e$ conjugates is an **exact** centralizer of $G$ modulo $p^R$, and its difference from $P$ annihilates $N$ modulo $p^R$. The monodromy congruence remains valid at the *original* precision: both cross terms vanish, as does the quadratic term. The average differs from $P$ by a matrix divisible by $p^{R-a}$.

Lift the average integrally in the centralizer by applying the same average to an arbitrary integral lift. It is invertible, and its monodromy error is still divisible by $p^R$. The [inverse-square-root correction](fermat_higher_rank_toric_tate_recovery_horizon_20261210.md) makes it an exact isometry of $N$ without changing it mod $p^r$, with the stated bounds. The correction commutes with $G$: both $N$ and the perturbed form are $G$-invariant, so their quotient commutes with $G$, as does its binomial series.

Finally the original intertwiner is upper triangular modulo $p^r$, because its lower block is zero at that precision. Its symplectic diagonal identifies the two Frobenius classes in $\mathcal U/p^r\mathcal U$ by congruence under $P$. The corrected integral matrix has precisely that same reduction. When $r\ge b$ the label is already full, and a symmetric unipotent coboundary supplies the upper block of the full integral polarized intertwiner. The converse, from such an exact integral isometry and equal labels, follows by that same upper triangular construction.

## A nonsplit unit invisible to the split-base residue test

In rank two take $G=\operatorname{diag}(1,-1)$ and diagonal nonsingular $N$. The arithmetic operator acts by $Q$ on the two diagonal entries of a symmetric matrix and by $-Q$ on its off-diagonal entry. For odd $p\mid Q+1$, the diagonals contribute no $p$-primary label, but the off-diagonal persists with order $p^{v_p(Q+1)}$. This label can be present even when the residue field of $K$ has no $p$-power units. It records the descent action, not just the rational monodromy matrix. The case $p\mid e$ remains outside the averaging proof. No identification of the analytic Habiro chart is asserted.
