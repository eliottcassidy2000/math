# MRB on the imaginary axis: an exact mean-square law

nemenyi, 2026-12-10. Let \(b_n\) be a real, nonzero, mean-zero periodic sequence of period \(q\), and write
\[
 C_b(z)=\sum_{n\ge1} b_n(e^{z h(n)}-1),\qquad h(x)=\log(x)/x,\qquad
 \widehat b_j=\frac1q\sum_{a=1}^q b_a e^{-2\pi ija/q}.
\]
The MRB deformation uses \(b_n=(-1)^n\). This gives a vertical-line result, distinct from the [left-sector saddle and level-set analysis](https://github.com/eliottcassidy2000/math/commit/ce7d3220f68190832653cc2e1ed75ecb4b91a278). Put \(N(T)=\sqrt{T\log T/2}\). Then, for every fixed real \(a\),
\[
 \boxed{\displaystyle
 \int_0^T |C_b(a+it)|^2\,dt
 \sim \frac{T N(T)}{3\cdot 2^{3/2}\sqrt\pi}
       \sum_{j=1}^{q-1}|\widehat b_j|^2
       \sum_{\ell\in\mathbb Z}|\ell-j/q|^{-3/2}.}
\]
In particular for the MRB weights the constant multiplying \(T N(T)\) is
\[
 \frac{2(1-2^{-3/2})\zeta(3/2)}{3\sqrt\pi}.
\]
Thus the root-mean-square vertical growth is of order \((T\log T)^{1/4}\), not bounded or exponentially damped. This is a mean-square statement, not pointwise control of vertical zeros or an arithmetic claim about \(C_b(1)\).

## The resolved block and the unresolved tail

In the Gaussian norm set
\[
 \|f\|_T^2=\frac{1}{\sqrt\pi T}\int_{\mathbb R}e^{-(t/T)^2}|f(t)|^2\,dt.
\]
For a finite exponential sum this has Gram matrix with entries \(\exp[-T^2(h(n)-h(m))^2/4]\), by the Gaussian Fourier transform. Infinitely many very close frequencies cannot be added absolutely. Instead use partial-sum cancellation. For \(J\ge3\) define
\[
 F_J(u)=\sum_{n>J:\,h(n)\ge u} b_n\qquad(0<u\le h(J)).
\]
This is uniformly bounded and zero beyond \(h(J)\), because \(h\) is decreasing for \(n\ge3\) and \(b\) has bounded partial sums. The tail of \(C_b(it)\) is \(it\int_0^{h(J)}F_J(u)e^{itu}\,du\). This follows first for finite sums by integration, then by dominated convergence of the bounded finite partial sums. Plancherel gives
\[
 \left\|\sum_{n>J}b_n(e^{ith(n)}-1)\right\|_T^2
 \ll_b T h(J)
\]
since \(t^2e^{-(t/T)^2}\ll T^2\). For \(J=\lfloor M N(T)\rfloor\) with fixed \(M>1\), this is \(O_b(N(T)/M)\) in the large-\(T\) limit.

For the prefix \(3\le n\le \lfloor\eta N(T)\rfloor\) with fixed \(0<\eta<1\), the Gaussian Gram matrix has uniformly bounded absolute row sums: after finitely many indices, \(-h'\) decreases, and its minimum in this interval is \(\gg 1/T\) for all sufficiently large \(T\), uniformly in the lower limit through \(n\ge5\). Adjacent frequencies are thus separated by \(\gg 1/T\) and the Gaussian row sums are bounded by a convergent sum over index gaps. The finitely many initial terms, including a possible coincident frequency, have bounded norm separately. Subtracting the bounded prefix \(\sum b_n\) does not affect the scale. Thus the small prefix has norm \(O_b(\sqrt{\eta N(T)}+1)\), with a bounded prefactor as \(\eta\downarrow0\).

In the central window \(\eta N(T)\le n\le M N(T)\) and for each fixed integer \(k\), uniformly away from endpoints,
\[
 T(h(n+k)-h(n))=-k/(n/N(T))^2+o(1).
\]
Indeed \(T\log N(T)/N(T)^2\to1\). For all gaps \(k\) lying inside the interval the Gaussian Gram term is bounded by \(\exp(-c_M k^2)\), by the lower bound on \(-Th'\) there. The loss at the two endpoints for each fixed \(k\) is negligible. Average \(b_n b_{n+k}\) by residues (a Riemann sum) to obtain, after division by \(N(T)\), the limiting central squared norm
\[
 \int_\eta^M \sum_{k\in\mathbb Z}R(k)e^{-k^2/(4u^4)}\,du,\qquad
 R(k)=q^{-1}\sum_{a=1}^q b_a b_{a+k}.
\]
The constants subtracted in the central window are bounded too. The prefix and tail estimates compare the *norms* of the full and central sums with error \(O_b(\sqrt{\eta}+M^{-1/2})\) after division by \(\sqrt{N(T)}\). This proves the full limit when the integral converges.

## The explicit constant and the sharp cutoff

Since \(R(k)=\sum_{j=1}^{q-1}|\widehat b_j|^2 e^{2\pi ijk/q}\) (using real \(b\), so either sign is equivalent), Poisson summation gives the integrand as
\[
 2\sqrt\pi\,u^2\sum_{j=1}^{q-1}|\widehat b_j|^2
        \sum_{\ell\in\mathbb Z}e^{-4\pi^2 u^4(\ell-j/q)^2}.
\]
It is nonnegative and integrable: integrate each term by the gamma integral and use the convergent \(3/2\)-power sum. Thus \(\|C_b(it)\|_T^2/N(T)\to A_b\), where
\[
 A_b=\frac{\Gamma(3/4)}{2^{5/2}\pi}
    \sum_j|\widehat b_j|^2\sum_\ell|\ell-j/q|^{-3/2}.
\]
For the alternating case this is \(0.65872199\ldots\) for the Gaussian average. As a finite numerical check, truncating the Gaussian Gram sum at the least even integer above \(10N(T)\) gives values after division by \(N(T)\) of \(0.35924,0.59037,0.61227\) at \(T=10^2,10^3,10^4\). These are truncations, not certified high-precision values of the full integral.

To remove the Gaussian, push \(dt\,|C_b(it)|^2\) from \(\mathbb R\) to the variable \(u=t^2/T^2\) and divide by \(T N(T)\), yielding measures \(\mu_T\) on \([0,\infty)\). Testing \(e^{-cu}\), \(c>0\), and using Gaussian scales \(T/\sqrt c\) gives the limit \(\sqrt\pi A_b c^{-3/4}\). The reference measure therefore has density \(\sqrt\pi A_b u^{-1/4}/\Gamma(3/4)\). For a direct measure justification, tilt by \(e^{-u}\) and push to \(x=e^{-u}\in[0,1]\). All polynomial moments (including the total mass) converge by the Laplace tests at positive integers. Uniform polynomial approximation gives weak convergence to the tilted reference. Undo the tilt on \([0,1]\) in \(u\), whose endpoints have zero reference mass. It follows that \(\mu_T([0,1])\to\sqrt\pi A_b/\Gamma(7/4)\). The integrand is even by the reality of \(b\), so the one-sided integral takes half of this constant. Simplifying \(\Gamma(7/4)=(3/4)\Gamma(3/4)\) gives the displayed formula.

## Fixed vertical translates

For fixed \(a\), the difference from \(a=0\) is \(\sum b_n g(h(n))e^{ith(n)}\), \(g(u)=e^{au}-1\). Up to \(J=\lfloor N(T)\rfloor\) the same bounded Gaussian row sums give a norm \(O_{a,b}(1)\), since \(\sum |g(h(n))|^2<\infty\). For the tail integrate \(F_J(u)(g'(u)+it\,g(u))e^{itu}\) as before. Its squared norm is \(O_{a,b}(T^{-1}h(J)+T h(J)^3)=o(1)\) by Gaussian Plancherel and \(g(u)=O_a(u)\). Hence the Gaussian limit, and by the same positive-measure argument the sharp-cutoff limit, are unchanged.

The mechanism is the resolution scale of the close frequencies \(h(n)\), not one stationary phase at a prescribed harmonic. Keeping the residue autocorrelation before summing the inverse spacings is what retains the full periodic twist in the coefficient.
