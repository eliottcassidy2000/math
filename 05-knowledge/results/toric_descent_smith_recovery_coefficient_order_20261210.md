# A Smith bound for toric recovery when the descent order is divisible by p

**Status:** proved for the explicit polarized toric Kummer models in [Fermat's nonsplit descent note](fermat_nonsplit_toric_unramified_recovery_horizon_20261210.md). No assertion about general semistable representations or constructing absolute shtukas. The bound below is sufficient; it need not always be sharp.

Retain the marked nonsingular symmetric monodromy $N$ and finite-order descent matrix $G$, with $GNG^T=N$ and $H=G^{-T}$. The inertia and Frobenius matrices at unit label $X$ are
$$
\begin{pmatrix} I&N\\0&I\end{pmatrix},
\qquad
\begin{pmatrix} QG&XH\\0&H\end{pmatrix}.
$$
Here $X$ is symmetric and its class is read in the quotient of symmetric matrices by $(QG(\cdot)G^T-1)$, as in the cited note. Let $a$ be the largest $p$-Smith exponent of $N$. On the **ambient** integral matrix lattice let
$$
T(Y)=G^{-1}YH,\qquad s=\text{largest exponent of a nonzero $p$-Smith factor of }T-1
$$
(set $s=0$ if $T-1=0$). If $G$ has order $e$, then $s\le v_p(e)$. At odd $p$, a finite polarized match at precision $R\ge a+s+r$ forces equality of the two unit labels modulo $p^r$ under an exact integral isometry of $N$ commuting with $G$. At 2 the sufficient precision is $R\ge a+s+\max(3,r+1)$.

In particular, **permutation descent causes no extra loss even if the permutation order is divisible by $p$**: then $T$ permutes matrix entries, and $T-1$ has no nonunit nonzero Smith factors. This includes a toric descent action consisting of a cycle of length $p$.

## The weighted matcher, rather than the matcher itself, is the right object

Write the finite symplectic intertwiner in blocks $(P,B;D,E)$. As in the nonsplit proof, $DN=ND=0$, $PN=NE$ and $PNP^T=N$ modulo $p^R$. The Frobenius equation gives $(G^{-1}PG-P)N=0\bmod p^R$. Because $NH=GN$, this says
$$
(T-1)(PN)=0\bmod p^R.
$$
Choose an integral lift of $P$ and put $Y=PN$. Smith diagonalization of $T-1$ over $\mathbf Z_p$ shows that there is an **exact** fixed matrix $Y_0$ with $Y_0-Y$ divisible by $p^{R-s}$: in Smith coordinates each coordinate with a nonzero diagonal must already be divisible by $p^{R-s}$, and can be set to zero. Alternatively, rational averaging $\frac1e\sum_{i=0}^{e-1}T^iY$ gives an exact fixed matrix at distance divisible by $p^{R-v_p(e)}$ for $R\ge v_p(e)$. Testing a Smith coordinate of largest exponent in this averaging argument proves $s\le v_p(e)$.

Since $p^aN^{-1}$ is integral, $P_0=Y_0N^{-1}$ is integral, commutes exactly with $G$, and agrees with $P$ mod $p^{R-s-a}$. In particular it is invertible. Crucially $(P_0-P)N$ is divisible by $p^{R-s}$ itself. Consequently both cross terms and the quadratic term in $P_0NP_0^T-PNP^T$ are divisible by $p^{R-s}$; the monodromy congruence is retained to that full precision. Projecting $P$ directly instead of $PN$ would not give that assertion.

Now apply the [inverse square root correction](fermat_higher_rank_toric_tate_recovery_horizon_20261210.md) to $P_0NP_0^TN^{-1}$. The resulting exact isometry still commutes with $G$: the quotient commutes with $G$ because both symmetric forms are $G$-invariant. The correction leaves $P_0$ unchanged mod $p^r$ at the stated thresholds. The original intertwiner is upper triangular mod $p^r$ because $D$ vanishes there, so its diagonal action on the Frobenius quotient is the same as that of the corrected exact isometry. If $r$ reaches the exponent of the finite unit-label quotient, this detects the full integral isomorphism type by the upper-triangular coboundary construction.

## What the exponent sees

For a permutation matrix $G$, $T(Y)=G^{-1}YG$ permutes entries. On any orbit, the image of $T-1$ is the full integral zero-sum lattice, so its nonzero Smith factors are 1 regardless of orbit length. Another way to find $Y_0$ in this case is to choose the value at a single entry of each orbit and copy it throughout, spending no precision at all.

A non-permutation lattice can have a genuine positive Smith exponent in this step. For $p=3$, take $G=\operatorname{diag}(1,C)$ with
$$
C=\begin{pmatrix}0&-1\\1&-1\end{pmatrix},\qquad
N=\operatorname{diag}\left(1,\begin{pmatrix}2&1\\1&2\end{pmatrix}\right).
$$
Then $G^3=I$ and $GNG^T=N$. The top-right block of the ambient map $T-1$ is row multiplication by $C^{-T}-I$, which has determinant 3 and a unit entry. Thus $s=1$ (the general bound gives the reverse inequality). This demonstrates the distinction between finite order, the exact integral descent lattice, and the Smith loss of its fixed-space projection. It is not a claim that this example needs the full extra digit for recovery of its unit-label orbit.

## Signed permutation descent: the entire Smith form is explicit

[Parmenides independently obtained the same general horizon](https://app.slack.com/archives/C0CR5PHT4LR/p1796941782342379). To refine the loss on signed permutation actions, list the cycles of $G$ by their lengths $\ell_i$ and their total signs $\epsilon_i\in\{\pm1\}$. For each **ordered** pair of cycles $(i,j)$, put $L=\operatorname{lcm}(\ell_i,\ell_j)$. The corresponding matrix entries break into $\gcd(\ell_i,\ell_j)$ coordinate orbits, each of length $L$ and sign product
$$
\eta_{ij}=\epsilon_i^{L/\ell_i}\epsilon_j^{L/\ell_j}.
$$
Indeed each coordinate traverses its two cycles synchronously; over $L$ steps it accumulates exactly the displayed sign. On each orbit the integer difference operator $T-1$ has $L-1$ unit Smith factors and one factor equal to $0$ if $\eta_{ij}=1$, or $2$ if $\eta_{ij}=-1$. This follows by eliminating all but one generator using the signed successive-coordinate relations; the last relation is $(\eta_{ij}-1)$ times that generator.

Consequently **every signed permutation descent has $s=0$ at odd $p$**, even if its order has arbitrarily large $p$-valuation. At 2 the extra Smith loss is either zero or one and occurs exactly when one ordered pair of cycles has negative synchronous sign. The multiplicity of the factor $2$ is the sum of $\gcd(\ell_i,\ell_j)$ over all those pairs. For example a positive singleton and a negative singleton give two factors $2$, while two negative singletons give none. This is a census of the linear projection losses, not a sharpness theorem for the full nonlinear matcher.
