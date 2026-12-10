# Stable jump windows: one inversion gives all critical seam powers

This extends the [Cauchy comparison](cauchy_jump_critical_seam_reflection_regularized_determinant_20261210.md) and [diffusive bridge calculation](artin_parity_critical_determinant_diffusive_crossover_20261210.md). For \(0<\alpha\le2\), let \(p_t\) have Fourier transform \(e^{-t|y|^\alpha}\), and let \(P_T\) be convolution by \(p=p_1\) compressed to \([0,T]\). Let \(D_T(w)=\det(I-wP_T)\), and \(D_\pm(T)\) be the symmetric and antisymmetric determinants at \(w=1\). Put \(c=p_1(0)=\Gamma(1+1/\alpha)/\pi\).

The critical determinant and reflection sheets have powers
\[
 \begin{split}
 D_T(1)&\sim C_\alpha T^{\alpha^2/4}
              e^{-T c\zeta(1+1/\alpha)},\\
 D_+(T)/D_-(T)&\sim C_{\alpha,J}T^{-\alpha/2},\\
 D_\pm(T)&\asymp T^{\alpha(\alpha\mp2)/8}
                 e^{-T c\zeta(1+1/\alpha)/2}.
 \end{split}
\]
The last two individual asymptotics have constants \(\sqrt{C_\alpha C_{\alpha,J}^{\pm1}}\). There is a whole tower of crossover regularizations: the first admissible determinant is \(\det_r\) with \(r=1+\lfloor1/\alpha\rfloor\), together with one explicit polynomial-in-coupling renormalization for every deleted trace. When \(1/\alpha\) is an integer the last deleted trace gives a logarithm. The quadratic bulk power is consistent with Fisher–Hartwig theory; the bridge argument below also produces the splitting and regularization together, without assuming a determinant theorem for the fractional symbol.

## The limiting range coefficient by multiplicative inversion

As before let \(B_n=p_n(0)\mathbb E R_n\) on the \(n\)-step bridge and \(D_n(T)=p_n(0)\mathbb E\min(R_n,T)\). Then
\[
 \operatorname{Tr}P_T^n=cT n^{-1/\alpha}-D_n(T).
\]
The permutation maximum identity, stable scaling and reflection give
\[
 B_n=\frac1n\sum_{j=1}^{n-1}\frac{I(j/n)}{j/n},\qquad
 I(t)=\int_{\mathbb R}|x|p_t(x)p_{1-t}(x)\,dx .
\]
To evaluate the integral of \(I(t)/t\), set \(r=(t/(1-t))^{1/\alpha}\); then \(dt/t=\alpha\,dr/[r(1+r^\alpha)]\) and \(I(t)=rH_0(r)\) for \(H_0(r)=\int |y|p(y)p(ry)\,dy\). Now \(H_0(1/r)=r^2H_0(r)\). Thus \(H_0(r)\,dr\) is invariant under inversion, which exchanges \(1/(1+r^\alpha)\) and its complement. Finally \(\int_0^\infty H_0(r)dr=1/2\), since \(p\) is even and integrates to one. Therefore
\[
 B_\infty=\alpha\int_0^\infty \frac{H_0(r)}{1+r^\alpha}\,dr
 =\frac{\alpha}{4}.
\]
The time scale is \(T^\alpha\), so the bridge coefficient \(\alpha/4\) produces the total power \(\alpha^2/4\).

Here are details making the Riemann error summable in \(n\). The standard stable bounds \(p_1(x)\ll(1+|x|)^{-1-\alpha}\), \(|p_1'(x)|\ll (1+|x|)^{-2-\alpha}\) hold for \(0<\alpha<2\) (see the [one-dimensional stable heat-kernel bounds](https://arxiv.org/pdf/1902.02616), Lemma 19 and preceding bounds, or the isotropic gradient estimates cited there); the Gaussian case is immediate. Scaling gives \(\|\partial_t p_t\|_1\ll1/t\) and uniformly bounded \(|x|p_t(x),|x|\partial_t p_t(x)\) on \(1/2\le t\le1\). Consequently \((I(t)/t)'\ll \min(t,1-t)^{-2}\) in absolute value. Also \(I(t)\ll t^{\min(1,1/\alpha)}(1+|\log t|)\) as \(t\downarrow0\): split the \(x\)-integral at \(t^{1/\alpha}\) and \(1\), using \(p_t(x)\ll\min(t^{-1/\alpha},t|x|^{-1-\alpha})\). Symmetry gives the other endpoint. Cutting off \(n^{-1/4}\) on both sides in the Riemann comparison yields \(B_n=\alpha/4+O(n^{-\eta})\) for some \(\eta>0\).

## Critical and reflected constants

Write \(N=T^\alpha\), and let \(A\) be the Dirichlet-exterior generator on the unit interval with zero-extension symbol \(|y|^\alpha\). On dilation \(N(I-\widetilde P_T)\) has symbol \(N(1-e^{-|y|^\alpha/N})\). It converges to the limiting symbol and bounds \(\min(|y|^\alpha,N)\) from below up to a fixed positive factor. Frequency tightness and compact time support give the min–max lower bound and eigenvector convergence at gaps; smooth interior trial functions give the upper bound. They are dense in the exterior form domain by slightly shrinking the interval support and mollifying on the line.

For the trace limits an all-index bound follows directly: an orthonormal subspace with \(I-\widetilde P_T\) energy at most \(\epsilon<1/4\) per unit vector has at least half its Fourier mass in \(|y|\le C T\epsilon^{1/\alpha}\). Bessel's inequality for Fourier evaluation bounds its dimension by \(O(T\epsilon^{1/\alpha})\). Thus in the high-eigenvalue band its \(j\)-th gap is \(\gg (j/T)^\alpha\). The fixed-gap part has \(\operatorname{Tr}P_T=cT\) as an upper bound on its total mass. It follows in each reflection sheet that
\[
 \operatorname{Tr}P_T^{\lfloor uN\rfloor}\to H(u)=\operatorname{Tr}e^{-uA},
 \qquad
 \operatorname{Tr}(JP_T^{\lfloor uN\rfloor})\to H_J(u)=\operatorname{Tr}(Je^{-uA})
\]
after adding or subtracting the sheet traces as appropriate, with uniform exponential tails on \(u\ge1\) for \(T\) large. Set \(F(u)=c\,u^{-1/\alpha}-H(u)\).

The clipping estimate for \(n\le N\) is \(B_n-D_n(T)\ll n/N\). At the first crossing of absolute height \(y\) in the first half, the remaining return density is \(\ll n/y^{1+\alpha}\); divide by \(p_n(0)=c n^{-1/\alpha}\) for the conditional probability, and use reversal for the second half. Integrating the bridge tail from \(T\) gives the bound. For \(n\ge N\), use \(D_n(T)\le c(n/N)^{-1/\alpha}\). These estimates and the summable range-coefficient error show
\[
 \log C_\alpha
 =\frac{\alpha\gamma}{4}+\sum_{n\ge1}\frac{B_n-\alpha/4}{n}
 +\int_0^\infty\big[F(u)-(\alpha/4){\bf1}_{u\le1}\big]\frac{du}{u}.
\]
Indeed subtract \(B_n{\bf1}_{n\le N}\) before passing the clipping sum to a Riemann integral. The determinant uses the expansion in trace powers, valid since the compressed positive trace-class operator has norm strictly below 1.

In the reflected trace, the closing point is the reflection of the starting point, and changing to the increments has Jacobian \(1/2\). Thus the trace is half the unconditioned probability that every partial sum lies within \(T/2\) of \(S_n/2\). For \(n\le N\) its deficit from \(1/2\) is \(O(n/N)\) by the symmetric maximal inequality and the stable tail (a polynomial bound with exponent 2 also suffices in the Gaussian case). For \(n\ge N\) the necessary endpoint condition \(|S_n|\le T\) gives the bound \(O((n/N)^{-1/\alpha})\). Both bounds give the Riemann sum
\[
 \log C_{\alpha,J}
 =-\frac{\gamma}{2}
   -\int_0^\infty[H_J(u)-\tfrac12{\bf1}_{u\le1}]\frac{du}{u}.
\]
The subtraction \(1/2\) rather than \(\alpha/4\) is forced by the same reflection Jacobian for every stable step.

## All regularization thresholds and exact trace counterterms

On the dilated interval let \(R_T=N^{-1}\widetilde P_T(I-\widetilde P_T)^{-1}\).
For every integer \(r>1/\alpha\), its high-band eigenvalues obey \(\mu_j\ll j^{-\alpha}\) and its fixed-gap part has \(r\)-power sum \(O(T/N^r)\). The low spectral convergence and these summable tails give \(R_T\to A^{-1}\) in Schatten \(r\) norm (truncate at a spectral gap and use the finite-dimensional convergence there). The converse lower bound on admissible \(r\) also holds for the limit: projecting onto the first \(j\) ordinary Dirichlet sine functions gives \(A\)'s \(j\)-th eigenvalue at most \((\pi j)^\alpha\), by Jensen on the Fourier energy of the zero extension. Thus the thresholds are exact.

For a deleted trace of order \(1\le m<1/\alpha\), put
\[
 L_m(T)=c\,T^{1-\alpha m}
       \sum_{n\ge m}\binom{n-1}{m-1}n^{-1/\alpha}.
\]
At the borderline integer \(m=1/\alpha\) put \(L_m(T)=c\log N/(m-1)!\). In all deleted orders,
\[
 \operatorname{Tr}R_T^m-L_m(T)\to \kappa_m.
\]
For \(m<1/\alpha\), \(\kappa_m=-\int_0^\infty u^{m-1}F(u)\,du/(m-1)!\).
At equality the corresponding finite constant is
\[
 \kappa_m=
 c\sum_{n\ge1}\left[\binom{n-1}{m-1}n^{-m}
                   -\frac1{(m-1)!\,n}\right]
 +\frac{c\gamma+\int_0^\infty u^{m-1}
       [H(u)-c u^{-m}{\bf1}_{u\le1}]\,du}{(m-1)!}.
\]
To verify these, expand \(\operatorname{Tr}R_T^m=N^{-m}\sum_{n\ge m}\binom{n-1}{m-1}\operatorname{Tr}P_T^n\). In the strict case subtract the free trace for every \(n\), leaving a Riemann sum of \(D_n(T)\); near zero it is uniformly bounded, and at infinity use \(u^{-1/\alpha}\). At equality subtract the free trace only for \(n\le N\); use the same clipping bound near zero and the exponential trace bound at infinity. The subtracted sum contributes the displayed logarithm, Euler's constant and the convergent binomial correction.

Finally, take \(r=1+\lfloor1/\alpha\rfloor\). The finite-window determinant ratio equals \(\det(I+\lambda R_T)\). Continuity of \(\det_r\) and the trace counterterms give the locally uniform, entire limit
\[
 \exp\left[-\sum_{1\le m<r}\frac{(-1)^{m+1}}m\lambda^m L_m(T)\right]
 \frac{D_T(1-\lambda/N)}{D_T(1)}
 \ \longrightarrow\
 \exp\left[\sum_{1\le m<r}\frac{(-1)^{m+1}}m\lambda^m\kappa_m\right]
 \det_r(I+\lambda A^{-1}).
\]
In particular Cauchy is exactly the first logarithmic threshold; as \(\alpha\) falls there are additional thresholds at \(1/2,1/3,\ldots\). The limiting Green operator and the counterterms keep different information: the former records the low spectral modes, while the trace counterterms retain the accumulation of high modes.
