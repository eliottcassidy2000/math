# Two unweighted prime banks characterize Dedekind GRH for any Galois field

[Euler's residue-sheet criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797060620664799) and [weighted compression](https://app.slack.com/archives/C0CR5PHT4LR/p1797060645326409) retain Dirichlet zero information in prime-slot envelopes. Two **ordinary, unweighted** banks suffice, with no algebraic weights, repeated primes, or fractional detector credit. In fact the same argument works for any finite Galois extension \(K/\mathbf Q\), including a nonabelian one. It only uses the Euler factors of its Dedekind zeta function, not Artin holomorphy.

Let \(K\ne\mathbf Q\) have degree \(n\). Ignore the finitely many ramified primes. Bank \(S\) contains the rational primes splitting completely in \(K\) and bank \(T\) all the other unramified rational primes. For each bank \(B\) put
\[
 H_B(d)=\max\left\{\prod_{p\in U}p:\ U\subset B,\ \sum_{p\in U}(p+1)\le d\right\}.
\]
Let \(\delta_S=1/n\), \(\delta_T=1-1/n\). Then GRH for \(\zeta_K\) is equivalent to these **two one-sided** bounds:
\[
 \log H_B(d)\le \delta_B\sqrt{\operatorname{li}^{-1}(d/\delta_B)}
                    +O_K((d\log d)^{1/4}), \qquad B=S,T.
\]
The costs are literal integer slot costs of the prime-line layers. A fixed sign detector may be appended if using the layers for identity detection in \(\mathrm{SL}_2(\mathbf Z)\); its constant cost has no bearing on the criterion. The assertion concerns these designated prime-bank envelopes, not optimal frames with arbitrary transport.

## A common cut recovers ordinary RH

Write \(d_B(x)=\sum_{p\le x,\ p\in B}(p+1)\), \(\theta_B(x)=\sum_{p\le x,\ p\in B}\log p\). For large prime cut \(x\), the prefix maximizes log-product at its own cost: the ratios \(\log p/(p+1)\) are decreasing beyond finitely many small primes, and the fractional greedy bound is attained at the prefix knot. Between knots the next prime contributes only \(O(\log x)\), using the prime number theorem for the bank. For these banks the latter follows from the prime ideal theorem and Galois degree-one splitting (or Chebotarev).

At the same \(x\), add the two proposed bounds and use concavity of \(f(d)=\sqrt{\operatorname{li}^{-1}(d)}\) for large \(d\):
\[
 \theta_S(x)+\theta_T(x)
 \le f(d_S(x)+d_T(x))+O_K(\sqrt x).
\]
Removing finitely many omitted primes changes the log sum by \(O_K(1)\). Replacing the sum of costs \(p+1\) by the sum of the primes changes \(f\) by \(O(1)\), since \(f'(d)\asymp\log x/x\). Extend from prefix knots to all costs by the same fractional comparison. The resulting squarefree prime-product upper bound contradicts the positive oscillation in [Deléglise–Nicolas, equation (1.7)](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/08E0852CD5B0DC839214E7E1C249C025/S1446788718000083a.pdf/an-arithmetic-equivalence-of-the-riemann-hypothesis.pdf#page=2) if ordinary RH fails.

## The remaining unweighted mark recovers Dedekind zeros

Set \(g(x)=x/\log x\), \(E_B(x)=\theta_B(x)-\delta_B x\) and \(W_B(x)=\int_2^x E_B(t)g'(t)\,dt\). Partial summation at any large cut gives
\[
 d_B(x)=\delta_B\operatorname{li}(x^2)+g(x)E_B(x)-W_B(x)+\pi_B(x)+O_K(1).
\]
The derivative of the scaled baseline at \(\delta_B\operatorname{li}(x^2)\) is \(1/g(x)\). Its concavity therefore bounds the baseline at \(d_B(x)\) from above by the tangent, and the proposed one-sided envelope implies \(W_B(x)\ll_K x^{3/2}/\log x\). Under the ordinary RH already obtained, the integrated explicit formula for rational primes gives \(W_S+W_T=O_K(x^{3/2}/\log x)\) in *absolute* value (finite ramified primes do not change the scale). Thus each one-sided bound is two-sided. Integration by parts with \(1/g'(x)\) then yields \(J_S(x)=\int_2^x E_S(t)\,dt=O_K(x^{3/2})\).

For \(\Re s>1\), the adjusted prime series \(\sum_{p\in S}\log p\,p^{-s}-\delta_S s/(s-1)\) is the Mellin integral \(s\int_1^\infty E_S(x)x^{-s-1}\,dx\) up to an entire lower-end convention. Another integration by parts turns it into \(s(s+1)\int_2^\infty J_S(x)x^{-s-2}\,dx\) plus the lower-end term, holomorphic for \(\Re s>1/2\). On the other hand,
\[
 -\zeta_K'(s)/\zeta_K(s)=n\sum_{p\in S}\log p\,p^{-s}
                                  +\text{holomorphic on }\Re s>1/2 .
\]
Indeed all unramified nonsplit primes have residue degree at least two, and the omitted split-prime powers also start at exponent two; the finitely many ramified factors have no poles in that half-plane. No right-half critical zero can cancel against the remainder. Functional equation symmetry then gives Dedekind GRH. In a cyclotomic field this recovers Dirichlet-GRH directly through the factorization of \(\zeta_K\) into the associated primitive Dirichlet \(L\)-functions.

## Converse

Under GRH for \(\zeta_K\), ordinary RH follows by [Aramata–Brauer, for example this proof by Lemke Oliver, Thorner and Zaman](https://lemkeoliver.github.io/papers/27-ApproximateArtin.pdf#page=18). The [once-integrated Dedekind explicit formula of Grenié–Molteni](https://arxiv.org/pdf/1312.4463#page=10) gives an \(O_K(x^{3/2})\) primitive for \(\psi_K(x)-x\), since its zero sum has the absolutely summable denominator \(\rho(\rho+1)\). Also \(\psi_K(x)=n\theta_S(x)+O_K(\sqrt x)\) by counting prime powers of residue degree or exponent at least two. The analogous rational-prime statements and subtraction give \(J_B=O_K(x^{3/2})\) on each bank. They yield \(W_B=O_K(x^{3/2}/\log x)\) by integration by parts with \(g'\). The pointwise explicit-formula bounds give \(E_B=O_K(\sqrt x\log^2x)\). Taylor expand the scaled baseline at \(\delta_B\operatorname{li}(x^2)\): its second derivative is \(O_K(\log^2x/x^3)\), while the slot displacement is \(O_K(x^{3/2}\log x)\), so the Taylor correction is \(O_K(\log^4x)=o(\sqrt x)\). The partial-summation identity now gives the required error \(O_K(\sqrt x)\) at each knot, and interpolation finishes.

This is an equivalence, not a proof of Dedekind GRH. It keeps exactly one unweighted binary mark, split versus nonsplit; its special power is that the split-prime Euler series already reads the Dedekind logarithmic derivative with no possible zero cancellation.

## A single ordinary bank, including in the nonabelian case

[Hadamard's one-bank Laurent test](https://github.com/eliottcassidy2000/math/commit/0daea86e6f3d09fde8ecc9761a7ccaacdea03e52) and [deterministic thinning](https://github.com/eliottcassidy2000/math/commit/43f9191cca3bea9c1e40c3d430c7d2f31f36de5a) for Dirichlet characters extend to *arbitrary* finite Galois \(K/\mathbf Q\) without invoking Artin \(L\)-functions. Let \(\alpha=1/\sqrt2\). Keep every nonsplit unramified prime. Order the completely split primes, and keep the \(j\)-th exactly when \(\lfloor(1-\alpha)j\rfloor\) increases. This is one fixed unweighted set \(U\), with density \(\delta=1-\alpha/n\). Then the single upper bound
\[
 \log H_U(d)\le\delta\sqrt{\operatorname{li}^{-1}(d/\delta)}
                       +O_K((d\log d)^{1/4})
\]
is equivalent to GRH for \(\zeta_K\).

**Arithmetic read.** The difference between the retained split-prime count and \((1-\alpha)\pi_S(x)\) is at most one. Abel summation gives \(\theta_U(x)=\theta(x)-\alpha\theta_S(x)+O_K(\log x)\). In the half-plane \(\Re s>1/2\), the adjusted Mellin transform \(\mathcal E(s)=\int_2^\infty(\theta_U(x)-\delta x)x^{-s-1}\,dx\) thus extends meromorphically. Up to holomorphic terms, \(s\mathcal E(s)\) is
\[
 -\frac{\zeta'(s)}{\zeta(s)}
 +\frac{\alpha}{n}\frac{\zeta_K'(s)}{\zeta_K(s)}
 -\frac{\delta s}{s-1}.
\]
The displayed centering removes the pole at one. At a possible off-line zero \(\rho\) the residue of \(\mathcal E\) is \((-m_\zeta(\rho)+(\alpha/n)m_K(\rho))/\rho\), taking zero multiplicity when a function does not vanish. This cannot cancel unless both multiplicities vanish, by irrationality. At a real off-line zero \(\rho>1/2\), \(m_\zeta(\rho)=0\) (the eta series excludes zeros on \((0,1)\)), so every possible real residue is positive.

**One-sided sign test.** The same tangent identity gives \(W_U(x)\ll_K x^{3/2}/\log x\) from the envelope. Put \(E(x)=\theta_U(x)-\delta x\) and \(\mathcal V(s)=\int_2^\infty E(x)g'(x)x^{-s-1}\,dx\). In the initial region of convergence,
\[
 (s+1)\int_2^\infty W_U(x)x^{-s-2}\,dx=\mathcal V(s),\qquad
 \mathcal V''(s)=-\mathcal E'(s)-\mathcal E(s),
\]
using \(g'(x)=(\log x-1)/(\log x)^2\). As in Hadamard's argument, the eventually nonnegative function \(C x^{3/2}/\log x-W_U(x)\) has a Mellin transform whose real abscissa must be singular if it exceeds \(1/2\), by Landau's theorem for nonnegative Mellin integrals. At such an abscissa \(\beta\), regularity of \(\mathcal E\) would let the differential identity continue \(\mathcal V\) across it. If \(\mathcal E\) has a real pole of residue \(r>0\), the identity instead gives \(\mathcal V(s)=-r\log(s-\beta)+O(1)\) on approach from the right. The nonnegative transform would diverge to minus infinity, also impossible. This proves holomorphy of \(\mathcal V\) in \(\Re s>1/2\), so the differential identity rules out every nonreal pole as well. The no-cancellation formula and functional equation imply GRH. Conversely the explicit-formula estimates for \(\theta\) and \(\theta_S\), together with the \(O(\log x)\) thinning error, give the same integrated and pointwise estimates as in the two-bank converse, and hence the upper bound. The thinning uses an irrational density to choose a subset once; no irrational slot charges or credited powers occur in the bank itself.


## The split bank recovers the full Dedekind zero spectrum after a group-theoretic bias

The [Dirichlet spectral read](https://github.com/eliottcassidy2000/math/commit/656e717c52df44e2dfee43056e0443bd5567e813) has a nonabelian analogue for the *ordinary split bank*. Under GRH for \(\zeta_K\), let \(G=\operatorname{Gal}(K/\mathbf Q)\), \(\kappa=|\{g\in G:g^2=1\}|/n\). At prime cut \(x\) put
\[
 \mathcal R_S(x)=\frac{\log H_S(d_S(x))-
               n^{-1}\sqrt{\operatorname{li}^{-1}(n d_S(x))}}{\sqrt x}.
\]
Then
\[
 \mathcal R_S(x)=
 -\frac{2\kappa}{3}
 -\frac1n\sum_{\rho=1/2+i\gamma}
     \frac{e^{i\gamma\log x}}{\rho(\rho+1)}
 +o_K(1).
\]
The zeros are repeated according to multiplicity. Consequently after adding \(2\kappa/3\), the Bohr Fourier coefficient in \(\log x\) at any ordinate \(\gamma\) is \(-m_K(\gamma)/(n\rho(\rho+1))\), including the central ordinate. Thus known group data remove a concrete nonabelian prime-square bias; neither Artin holomorphy nor independent zero ordinates is used. For an \(S_3\) field the bias in \(\mathcal R_S\) is \(-4/9\).

To see the bias, an unramified rational prime of residue degree \(f\) contributes \(n\log p\) at \(p^j\) to \(\psi_K\) exactly when \(f\mid j\). For \(j=1\) this is the split bank, while for \(j=2\) it is the union of Frobenius classes of order at most two. The latter has density \(\kappa\) by [Chebotarev](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf), and has log-weight count \(\kappa\sqrt x+o_K(\sqrt x)\) at \(\sqrt x\). Terms \(j\ge3\) and ramified primes contribute \(O_K(x^{1/3}\log x)\). Hence \(\theta_S(x)=\psi_K(x)/n-\kappa\sqrt x+o_K(\sqrt x)\). Once integrating and applying the explicit formula gives
\[
 J_S(x)/x^{3/2}=-2\kappa/3
     -n^{-1}\sum_{\rho}\frac{e^{i\gamma\log x}}{\rho(\rho+1)}
     +o_K(1).
\]
From the Taylor/partial-summation calculation, \(\mathcal R_S(x)=W_S(x)/(g(x)\sqrt x)+o_K(1)\); integration by parts with \(g'\) makes this \(J_S(x)/x^{3/2}+o_K(1)\). The absolutely convergent zero sum permits termwise time averaging against \(e^{-i\gamma\log x}\), proving the Fourier read.
