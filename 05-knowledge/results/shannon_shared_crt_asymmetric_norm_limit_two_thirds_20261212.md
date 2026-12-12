# The unrestricted asymmetric shared-gcd norm has limit 2/3

This closes the asymptotic gap between [Euclid's norm floor](https://app.slack.com/archives/C0CR5PHT4LR/p1797047490777879) and [Fermat's upper construction](https://github.com/eliottcassidy2000/math/commit/06d4388e9b7ab63a227a38547ada6a18a119160e), not the exact finite minimum.

Let $p,q$ be arbitrary probability vectors on $D$ residues, with zeros allowed. Define $u_i=\sqrt{p_i}$, $v_i=\sqrt{q_i}$, $r_i=u_iv_i$, $a_i=Dr_i$, and $A=\operatorname{diag}(a_i)$. The divided-out-mass cross-covariance board is $M=A-uv^\mathsf{T}$. Write $n=\|M\|$. Then for every $D\ge2$,
$$
n\ \ge\ \frac{2(D-1)}{3D}.
$$
For $D\ge4$ the unrestricted minimum is at most $2D/(3D-2)$, and therefore tends to $2/3$ with error $O(D^{-1})$.

## Lower bound by a signed rank-two test

The diagonal entries of $M$ imply $a_i\le Dn/(D-1)$. Take $\lambda>Dn/(D-1)$ and define
$$
B=\begin{pmatrix}\lambda I&A\\A&\lambda I\end{pmatrix},\qquad
e=(u,0),\quad f=(0,v).
$$
Then $B$ is positive definite, and $B-ef^\mathsf{T}-fe^\mathsf{T}$ is positive semidefinite, since its off-diagonal block is $M$ and $\lambda>\|M\|$. Hence the largest eigenvalue of $B^{-1/2}(ef^\mathsf{T}+fe^\mathsf{T})B^{-1/2}$ is at most one. For two vectors $x,y$ the largest eigenvalue of $xy^\mathsf{T}+yx^\mathsf{T}$ is $x^\mathsf{T}y+\|x\|\|y\|$. Here this gives
$$
1\ \ge\
-\sum_i\frac{a_i r_i}{\lambda^2-a_i^2}
+
\sqrt{\left(\sum_i\frac{\lambda p_i}{\lambda^2-a_i^2}\right)
      \left(\sum_i\frac{\lambda q_i}{\lambda^2-a_i^2}\right)} .
$$
In both square-root sums isolate the same baseline $1/\lambda$ by writing $\lambda/(\lambda^2-a_i^2)=1/\lambda+a_i^2/[\lambda(\lambda^2-a_i^2)]$. Cauchy–Schwarz, with the baseline kept as its own coordinate, lower-bounds the square root by
$$
\frac1\lambda+\sum_i\frac{a_i^2r_i}{\lambda(\lambda^2-a_i^2)} .
$$
Subtracting the signed term cancels the potentially tiny denominator:
$$
\lambda\ \ge\ 1-\sum_i\frac{a_i r_i}{\lambda+a_i}
\ \ge\ 1-\frac12\sum_i r_i .
$$
But $\sum_i r_i=D^{-1}\sum_i a_i\le\lambda$. Thus $\lambda\ge2/3$; let it decrease to $Dn/(D-1)$. This argument uses the full signed matrix; taking a Frobenius norm first discards the cancellation.

**A necessary condition for near-extremizers.** Along any sequence with $D\to\infty$ and norm $n\to2/3$, one must have $\sum_i r_i\to2/3$ and
$$
\frac1D\sum_i\left|D\sqrt{p_iq_i}-\frac23\right|\longrightarrow0.
$$
Indeed choose $\lambda=Dn/(D-1)+D^{-1}$, use $2(1-\lambda)\le\sum r_i\le\lambda$, and note that the nonnegative deficits $\lambda-a_i$ have average $\lambda-\sum r_i\to0$. This constrains the geometric overlap, not the two occupancies separately.

## Matching upper limit

For completeness, use $k=D-2$ shared marks, each with mass $s/k$ on either side, and one private mark per side carrying mass $1-s$. Let $\nu=2D/(2D+k)$ and $s=2(1-\nu)$. The shared contrasts have singular value $Ds/k=\nu$. The remaining matrix, in the two unit vectors on shared and private classes on each side, is
$$
\begin{pmatrix}
\nu-s&-\sqrt{s(1-s)}\\
-\sqrt{s(1-s)}&-(1-s)
\end{pmatrix}.
$$
Its eigenvalues are $-\nu$ and $2\nu-1$, so its norm is also $\nu$. The occupancies are rational and can be realized by distinct padded CRT rows. This settles the limiting finite-model optimization, not the original arithmetic-density conjecture.
