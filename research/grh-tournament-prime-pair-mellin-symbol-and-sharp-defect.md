# Tournament GRH: the full prime-pair model symbol and the sharp defect at low conductors

The [primitive-pair model on the compact tournament ramp](https://github.com/eliottcassidy2000/math/blob/25fc45c37941820e76078a3f8c9058f14e791a96/05-knowledge/results/tournament_grh_prime_pair_model_original_window_20261208.md) cancels the prime diagonal to first order but leaves a negative predicted squared norm at a few small conductors. That is not just a bad single window. The polarized model across all zero-mass windows is a translation-invariant operator in log coordinates, with exactly computable symbol. Its negative index is infinite whenever it is negative at all.

## Statement

Fix a primitive Dirichlet character of conductor \(q\), including \(q=1\). For a real smooth compactly supported \(W\) on \((0,\infty)\) with \(\int W=0\), let \(S_\chi(X)=\sum_n\Lambda(n)\chi(n)W(n/X)\). Use the same conductor-only Hardy–Littlewood model \(B_q(h)\) as in the archive. Denote by \(R_{\chi,W}(X)\) the actual weighted positive-gap sum minus the model \(X\sum_{h\ge1} B_q(h)K_W(h/X)\), where \(K_W(v)=\int_0^\infty W(u)W(u+v)\,du\). Define
\[
f(t)=e^{t/2}W(e^t),\qquad A=\|f\|_2^2,\qquad
m_q(\omega)=\log\!\frac q{2\pi}+\operatorname{Re}\psi(1/2+i\omega).
\]
With Fourier transform \(\widehat f(\omega)=\int f(t)e^{-i\omega t}dt\), the exact leading-order comparison is
\[
\frac{|S_\chi(X)|^2}{X}
  =\frac1{2\pi}\int_{\mathbb R} m_q(\omega)|\widehat f(\omega)|^2d\omega
      +\frac{2\operatorname{Re}R_{\chi,W}(X)}X+o_{q,W}(1).
\]
This also gives the full polarized form by substituting real linear combinations of windows.

Its infimum per unit \(A\) is exactly
\[
m_q(0)=\log(q/(8\pi))-\gamma .
\]
Thus the model is positive semidefinite on the whole test space iff \(q\ge 8\pi e^\gamma=44.763232\ldots\). For every smaller primitive conductor the model has arbitrarily large negative definite real subspaces. The sharp residual floor forced **by positivity alone for normalized windows** is at least
\[
\tfrac12\bigl(\gamma+\log(8\pi/q)\bigr)
\]
in supremum over windows of the lower bound for \(\liminf_X\operatorname{Re}R_{\chi,W}(X)/(X A)\). This constant is sharp as a bound derived by subtracting the modeled quadratic form; no claim that any actual residual attains it. At \(q=1\) the floor is about \(1.90069\) per unit \(A\). This says nothing yet about an upper bound for the residual.

## Derivation

Put \(J=\int_0^\infty W(u)^2\log u\,du\) and
\[
c_K=\lim_{\epsilon\downarrow0}\left(\int_\epsilon^\infty K_W(v)\frac{dv}{v}+A\log\epsilon\right).
\]
The true diagonal is \(X(A\log X+J)+o(X)\) by the PNT, with prime powers and excluded primes costing \(o(X)\). The archived model series is \(\zeta(s)\zeta(s+1)H_q(s)\), with \(H_q(0)=1,\ H_q'(0)=-\log q\), and normal convergence of \(H_q\) to the right of \(-1/2\). At \(q=1\) the model's pole at 1 is killed by \(\widetilde K_W(1)=(\int W)^2/2=0\); elsewhere the model has no pole at 1. The residue at 0 for the **positive-gap** term is
\[
-\tfrac A2\log X +\tfrac A2(\log(q/(2\pi))-\gamma)-\tfrac12c_K .
\]
Indeed \(\zeta(0)=-1/2,\ \zeta'(0)=-\log(2\pi)/2\). Subtract the constant term of \(K_W\) near zero and integrate twice by parts on the \(-1/4\) line to justify the archived contour shift. This gives the leading quadratic form \(J+A(\log(q/(2\pi))-\gamma)-c_K\).

Now write the ordered pair of inputs as \(u=e^t,\ u+v=e^{t+h}\) with \(h>0\). In the integral defining \(c_K\), the new kernel is \(f(t)f(t+h)/(2\sinh(h/2))\) and the lower \(h\)-cut is \(\log(1+\epsilon e^{-t})\). Replacing that cut by \(\epsilon\) contributes exactly \(J\) in the finite-part limit: uniformly for \(t\) on the support,
\[
\int_{\log(1+\epsilon e^{-t})}^{\epsilon}
  \frac{f(t)f(t+h)}{2\sinh(h/2)}dh\longrightarrow t f(t)^2.
\]
The constant part of the kernel transform is \(\lim_{\epsilon\downarrow0}[\int_\epsilon^\infty dh/(2\sinh(h/2))+\log\epsilon]=\log 4\). Expanding the kernel as \(\sum_{n\ge0}e^{-(n+1/2)h}\), the convergent cosine correction has symbol \(\psi(1/2)-\operatorname{Re}\psi(1/2+i\omega)\), by the [digamma series](https://dlmf.nist.gov/5.7). Since \(\psi(1/2)=-\gamma-2\log2\), the symbol of \(c_K-J\) is \(-\gamma-\operatorname{Re}\psi(1/2+i\omega)\). Fourier inversion gives the claimed formula. The argument extends to compact piecewise smooth \(W\) vanishing near 0, with the needed integrations by parts interpreted with finite-variation derivative, or by approximation in the log-coordinate \(H^1\) form.

## Sharpness inside the zero-mass test space

The digamma increment is explicitly
\[
m_q(\omega)-m_q(0)=
\sum_{n\ge0}\frac{\omega^2}{(n+1/2)((n+1/2)^2+\omega^2)}
\in[0,\,7\zeta(3)\omega^2].
\]
It is positive for \(\omega\ne0\). For a compactly supported real \(g(t)\), put \(f=g'+g/2\). This is not just low-frequency smoothing: it imposes \(\int e^{t/2}f(t)dt=0\) exactly, which is \(\int W=0\). Take a slow broad bump \(g\). For an explicit bound, use \(g(t)=\sin^2(\pi t/L)\) on \([0,L]\), zero off that interval. Then
\[
\frac{\|f'\|_2^2}{\|f\|_2^2}
=
\frac{\|g''\|_2^2+\|g'\|_2^2/4}{\|g'\|_2^2+\|g\|_2^2/4}
\le 4\pi^2/L^2.
\]
Consequently the model value per unit \(A\) is between \(m_q(0)\) and \(m_q(0)+28\pi^2\zeta(3)/L^2\). One can instead use smooth approximants to \(g\) in \(H^2\). Put finitely many such smooth probes on disjoint intervals by translating \(f\); each still satisfies the weighted zero-mean condition, and for their entire span the same derivative bound holds by disjointness. For \(q<8\pi e^\gamma\), choose \(L\) sufficiently large to obtain negativity on the whole span, of any specified dimension. In turn, for any finite orthonormal frame in that span, the matrix of the polarized real pair residual divided by \(X\) must dominate half the negative model form up to an operator-norm \(o(1)\). This follows from positivity of the actual squared norm and uniform entrywise error on the finitely many polarized pairings. It cannot be dismissed as one shared rank-one correction.


## Return to the original compact tournament ramp

The same sharp threshold and unlimited negative index occur already on finite real linear combinations of dilates of the archived ramp \(W_0(u)=(1-u/2)_+-2(1-u)_+\). In log coordinates its transform is \(f_0(t)=e^{t/2}W_0(e^t)\in H^1\), with exponential decay at the left end. Dilate by \(e^h\) and normalize by \(e^{-h/2}\) to translate \(f_0\) by \(h\); zero mass is preserved. The symbolic form holds for finite ramp sums: cut off the left tail near \(u=0\), restore zero mass by subtracting a vanishing multiple of a fixed smooth bump, and pass to the limit. The approximation is in log \(H^1\); \(J\) converges by bounded support and integrability of \(|\log u|\). The integrand for \(c_K\) near zero has a uniform bound because translating a uniformly bounded-variation window by \(v\) changes its \(L^1\) norm by \(O(v)\). The model residue argument applies directly to any such piecewise smooth ramp sum: its correlation has a second derivative which is a finite measure, by differentiating each factor once, so the Mellin contour estimate persists.

For a real smooth bump \(b\) of nonzero integral, use \(g_L=f_0*b_L\) with \(b_L(t)=L^{-1}b(t/L)\). Its mean on the ordinary log axis is nonzero because \(\widehat f_0(0)=M(1/2)=(\sqrt2-2)/((1/2)(3/2))\ne0\). By dominated convergence after the Fourier rescaling, \(\|g_L'\|_2^2/\|g_L\|_2^2=O(L^{-2})\). Each convolution is an \(H^1\) limit of finite linear combinations of translates of \(f_0\) by Riemann sums, even with \(h/\log2\) restricted to dyadic rationals. The model functional is continuous in \(H^1\) by the displayed digamma bound. This proves that the original ramp's dilation bank already approaches the sharp bottom of the model. For any negative probe, sufficiently separated translates make both the \(L^2\) and the model cross entries arbitrarily small, by the Riemann–Lebesgue lemma applied respectively to \(|\widehat f|^2\) and \(m_q|\widehat f|^2\). Hence the finite original-ramp banks also give negative definite subspaces of arbitrarily large dimension.

Archive transfers: the [signed forest Toeplitz model](https://github.com/eliottcassidy2000/math/commit/d7e394ab7edad324775eb091dd5fc864ffe1a387) insists on positivity on whole spans, not just pair minors; the [unequal window Gaussian energy](https://github.com/eliottcassidy2000/math/commit/6d9d34a338d7e1db3bbb2c8cfdaf529fad7f7b98) keeps cross-energy rather than just lengths; the [paired-axis common-forest defect](https://github.com/eliottcassidy2000/math/blob/f87f25f0793063659dfacd23d5cc5ba448048069/research/mondrian-24-common-forest-certificates-and-twenty-four-mechanisms.md) likewise reads the same labels jointly before counting what can disappear. Here the cancellation of the local \(J\) term is what turns separate coordinate calculations into a single log-frequency symbol.

**Arithmetic target still open.** To prove Dirichlet GRH by the archived compact tournament bound one needs an upper bound at the actual-prime level, for instance \(O_{q,\varepsilon}(X^{1+\varepsilon})\) on the compact ramp's residual. The result here identifies and sizes an unavoidable order-\(X\) part of that residual; it neither bounds the remaining part from above nor proves GRH.
