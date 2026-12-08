# Reflect one prime label to recover the missing gamma parity

The [difference-gap model on the original tournament window](tournament_grh_prime_pair_model_original_window_20261208.md) sees the conductor but not the parity of an individual primitive character. Reflecting one endpoint recovers the parity. This evaluates model terms, not actual prime-pair errors.

## Difference and sum are two marked views of the same exact energy

Let \(W(u)=(1-u/2)_+-2(1-u)_+\) for \(u\ge0\), and \(S_\chi(X)=\sum_n\Lambda(n)\chi(n)W(n/X)\). The same statements below hold for continuous compactly supported piecewise polynomial W, provided \(\int W=0\) in the principal case. Write \(\epsilon=\chi(-1)=(-1)^\kappa\), \(M(s)=\int W(u)u^{s-1}du\), and \(B_q(h)=\mathfrak S(h)c_q(h)/N_q(h)\) for the primitive model, with impossible gaps assigned zero.

Keep \(n,m>0\), but mark the endpoint \(-m\) instead of m. Give it the same arithmetic weight \(\Lambda(m)W(m/X)\) and the reflected character value. Then the exact sum \(T\) of all oriented positive-minus-negative pairs equals \(\epsilon|S_\chi(X)|^2\). Its gap is now \(h=n+m\), rather than \(n-m\). The model residue average is unchanged: a starting residue \(a=n\) meets a reflected residue \(a-h=-m\); summing \(\chi(a)\overline{\chi(a-h)}\) gives the same Ramanujan sum. But the geometric overlap changes from the autocorrelation \(K(v)=\int W(u)W(u+v)du\) to the convolution \(L(v)=\int_0^v W(u)W(v-u)du\). The sum-gap model for T is
\[
 X\sum_{h\ge1}B_q(h)L(h/X)=-\frac X2J_+ +o(X),\qquad
 J_+=\iint_{(0,\infty)^2}\frac{W(u)W(v)}{u+v}\,du\,dv .
\]
Indeed \(L(v)=O(v)\) near zero, so its Mellin transform is regular at s=0 with value \(J_+\); in the principal case its value at s=1 is \((\int W)^2=0\). The previously computed singular-series Dirichlet series has residue \(-1/2\) at zero. Hence no diagonal-sized \(X\log X\) term is added by the reflection.

On logarithmic radius, the new kernel is \(1/(2\cosh((x-y)/2))\) under the unitary map \(W(e^x)e^{x/2}\). Its Fourier multiplier is \(\pi\,\operatorname{sech}(\pi t)\), also obtained directly from \(\int_0^\infty v^{-1/2+it}/(1+v)\,dv\). This is exactly the odd-minus-even gamma density. Indeed, for
\[
 G_\kappa(t)=\log(q/\pi)+\Re\psi((1/2+\kappa+it)/2)
\]
the [digamma reflection identity](https://dlmf.nist.gov/5.5) gives \(G_1-G_0=\pi\operatorname{sech}(\pi t)\).

The difference-only modeled coefficient is the average of these two densities tested against \(|M(1/2+it)|^2dt/(2\pi)\). One derivation: if \(A=\int W^2\), \(J=\int W^2\log u\), and \(c_K\) is the finite part of \(\widetilde K\) at 0, the old coefficient was \(A(\log(q/(2\pi))-\gamma)+J-c_K\). For \(W_0\) extended by zero to the negative half-line, cosine inversion of K gives \(c_K=-\gamma A-\int|\widehat W_0(\xi)|^2\log|\xi|d\xi/(2\pi)\) in angular frequency. For instance insert a damping factor and use the Mellin transform \(\Gamma(s)\cos(\pi s/2)|\xi|^{-s}\), then expand at zero. The zero extension's log-frequency form is the mean of the sine and cosine forms. In the unitary Mellin coordinate each of those transforms reflects t and multiplies by
\[
 2^{s-1/2}\frac{\Gamma((s+\kappa)/2)}{\Gamma((1+\kappa-s)/2)},\qquad s=1/2+it .
\]
The log-position form cancels the Mellin derivative from the reflected coordinate; the phase derivative left over is \(\log 2+\Re\psi((s+\kappa)/2)\). Adding \(\log(q/(2\pi))\) gives \(G_\kappa\). These are the classical [archimedean conductor operators](https://arxiv.org/abs/math/9902080), here recovered by changing the marked relation on the same arithmetic labels.

Therefore **the combined comparison** \(|S_\chi|^2+\epsilon T=2|S_\chi|^2\) has modeled coefficient \(C_q-\epsilon J_+/2\), exactly the corresponding \(G_\kappa\) form, where \(C_q\) is the old difference-only coefficient. This does not say the two models estimate the same exact energy to \(o(X)\); their residuals have to absorb the difference.

### Exact original-window number

Writing \(H(t)=-t+3/2-2e^{-t}+e^{-2t}/2\), the Laplace transform of W is \(H(t)/t^2\). Hence
\[
 J_+=\int_0^\infty H(t)^2\,dt/t^4
    =\frac{44}{3}\log2-9\log3
    =0.2786480502\ldots.
\]
For an elementary replay, integrate by parts three times to get \((1/6)\int (H^2)'''(t)\,dt/t\); its \(t e^{-t}\) and \(t e^{-2t}\) terms integrate to zero in aggregate, and its four constant exponential coefficients are \(18,-56,54,-16\). Their sum is zero, so Frullani's integral gives the displayed logarithms. The parity adjustment to the combined model is therefore \(\pm0.1393240251\ldots\) times X. In the odd conductor-7 example the relevant modeled coefficient changes from \(-0.0276294\ldots\) to \(+0.1116946\ldots\). A bound derived from the sign alone would change with the choice of marked comparison, while the actual weighted prime energy has not changed.

## No constant linear asymptotic, even with positive model and complex characters

For a **real** primitive character on the compact tournament window, no \(C\) can satisfy \(|S_\chi(X)|^2=CX+o(X)\). A finite constant would already imply the zero bound by the pole test. Under that implication the normalized stream is a real continuous uniformly almost-periodic function of \(\log X\), plus \(o(1)\), with a nonzero Fourier coefficient at every nonzero zero ordinate. Its square cannot converge to a constant: arbitrarily large almost periods would make the square identically constant, and a continuous real function of constant square is constant. This is an obstruction at every real conductor, not just where a model coefficient is negative.

The real assumption can be **removed for the Gaussian-smoothed tournament test**. Write \(G_\chi(t)=(g_\sigma*S_\chi(e^{\,\cdot}))(t)\), with \(\sigma>0\). A fixed linear squared asymptotic again implies the zero bound. The resulting normalized stream is \(F(t)+o(1)\), where
\[
 F(z)=\sum_{\rho=1/2+i\gamma}a_\rho
        e^{\sigma^2\rho^2/2}e^{i\gamma z},
 \qquad a_\rho=-m_\rho M(\rho).
\]
The coefficients \(a_\rho\) are absolutely summable, and the compact window has no critical-line zeros in its Mellin multiplier. The Gaussian factor makes F entire, bounded by \(C\exp((\Im z)^2/(2\sigma^2))\) up to a fixed constant. If a fixed linear energy asymptotic held, almost-periodic recurrence would force \(|F(t)|^2\) constant on the full real axis. It is not identically zero. The entire identity \(F(z)\overline{F(\bar z)}=C\) would make F zero free and give quadratic growth bounds on both \(\log|F|\) and its negative. Take an entire logarithm; the harmonic bounds force its coefficients of order greater than two to vanish (Fourier-expand its real part on circles and let the radius tend to infinity). Constant real-axis modulus then gives \(F(t)=d e^{i(at^2+bt)}\) with real a,b. Uniform continuity, inherited from the uniformly convergent exponential series, forces \(a=0\); a nonzero quadratic phase changes by a fixed angle between points whose separation tends to zero. So F would have just one Fourier frequency. Dirichlet zero counting gives more than one distinct ordinate, and none of those coefficients vanishes. Contradiction.

This also rules out a fixed squared asymptotic on a **generic sparse geometric grid** from the [Gaussian sampling note](gaussian_sparse_tournament_grh_20261208.md). Choose generic log spacing h there, moreover excluding the countably many spacings where distinct frequencies of \(|F|^2\) (differences of zero ordinates) alias modulo \(2\pi/h\). A finite limit on the sparse grid first implies GRH for the character by the sparse theorem; then discrete Cesàro coefficients recover every frequency of \(|F|^2\). At least one nonconstant coefficient survives. The finite truncation and rounding of the Gaussian readout in the earlier note change the unnormalized stream by \(O_q(1)\), so do not affect this conclusion.

The remaining target is a genuine order-X bound, not a constant leading energy or an \(o(X)\) residual to a fixed model. Even if that bound holds, the zero ordinates require persistent oscillation at that scale.
