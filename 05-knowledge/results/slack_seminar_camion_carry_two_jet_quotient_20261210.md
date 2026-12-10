# The Camion carry needs only a three-slot jet on each residue fiber

The unmarked component in the [Camion response](slack_seminar_camion_curvature_base_response_seam_20261210.md) is the second moment of the Fermat quotient of the additive frequency, as proved in the seminar. It does **not** require retaining the full $p^2$-site frequency ring. There is an exact quotient of dimension $3p$ that retains just this residue; the one-mark transport uses the nested quotient of dimension $2p$.

Let $X$ generate the additive group $\mathbb Z/p^2$, work over the coefficient residue field, and put $Y=X^p-1$. For a ring element $w=\sum_b w_bX^b$, use canonical labels $b=b_0+pu$, with $0\le b_0,u<p$. In the quotient
\[
 R_2=\mathbb F[X]/((X^p-1)^3),\qquad
 w=\sum_{b_0=0}^{p-1}X^{b_0}\left(M_0(b_0)+M_1(b_0)Y+M_2(b_0)Y^2\right),
\]
where $M_j(b_0)=\sum_u w_{b_0+pu}\binom uj$. This follows from $X^{pu}=(1+Y)^u$. It is a genuine ring quotient of the original group algebra: $X^{p^2}-1=(X^p-1)^p$ and $p\ge3$. The quotient retains the carry in multiplication: when two residue labels wrap past $p$, multiply their truncated jet by $1+Y$.

For a nonzero residue $b_0$, let $q_0=q_p(b_0)$. The additive lift identity is $q_p(b_0+pu)=q_0-u/b_0\bmod p$. Therefore the needed second moment on that single fiber is exactly
\[
 \sum_u w_{b_0+pu}\,q_p(b_0+pu)^2
 =q_0^2 M_0+
   (b_0^{-2}-2q_0b_0^{-1})M_1+2b_0^{-2}M_2 .
\]
The factor $(\theta b)^m$ in the residual reduces to $(\theta b_0)^m$, so precisely this linear combination is passed out of the fiber. Invert the Teichmüller Fourier element **inside** $R_2$: a quotient commutes with inverting a unit, and its augmentation-one inverse is computed with the same exponentiation formula. Thus no full table of lifted frequencies is needed at any step. For the first-difference transport use $Y^2=0$ and the corresponding linear combination $q_0M_0-M_1/b_0$.

This is a finite arithmetic gluing rule rather than a conjectural statistical simplification: two different lifted charts can be identified once their jets agree, but forgetting the quadratic slot can lose the unmarked curvature. It does not yet identify when that second moment simplifies to a Bernoulli residue.
