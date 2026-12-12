# Two restart probes detect an atomless, logarithmically singular lower rate edge

**Dec 12, 2026.** Suppose a nonconstant finite Thorin rate law has lower endpoint \(\theta_0\) and its original positive rate \(\Theta\) has \(\mathbb E|\log\Theta|<\infty\). Put \(X=\Theta-\theta_0\). Here \(X>0\) a.s., and \(F(u)=\Pr(X\le u)\) is assumed slowly varying at zero with \(F(u)\downarrow0\). We do **not** assume \(\mathbb E|\log X|<\infty\). This complements [Euler's atomless edge with an integrable log distance](https://app.slack.com/archives/C0CR5PHT4LR/p1797046325272199) and [his no-log-moment atom case](https://app.slack.com/archives/C0CR5PHT4LR/p1797046335119869). The upper rate tail may be arbitrary subject to the original log moment. The only new lower-edge regular-variation index needed when the negative log moment diverges is zero, since every strictly positive lower-edge index implies integrability.

Let \(R_t\) be the Dirichlet mean of \(X\) at concentration \(t>0\), \(L_t(x)=\mathbb E e^{-xR_t}\), and
\[
 G(u)=\exp\{-\mathbb E\log(X+u)\}.
\]
The endpoint shift adds only a common \(e^{-\theta_0x}\) to the unshifted Laplace functions. Then the exact lower-edge asymptotic is
\[
             L_t(x)\sim \Gamma(t+1)\,x^{-t}\,F(1/x)\,G(1/x)^t.
\]
In particular, the cutoff log expectation may diverge, but its logarithm enters **linearly in \(t\)** and cancels from the restart comparison.

## Proof with only one transform derivative

The [Cifarelli–Regazzini / Markov–Krein identity](https://arxiv.org/abs/math/0505606) gives
\[
 H_t(u)=G(u)^t=\frac1{\Gamma(t)}\int_0^\infty x^{t-1}e^{-ux}L_t(x)\,dx,\qquad u>0.
\]
The positive log moment is sufficient for each cutoff expectation. For fixed \(c>0\) the difference of the two log integrands at \(cu,u\) is bounded by \(|\log c|\) and tends to zero for every \(X>0\). Thus \(G\) is slowly varying even when it diverges at zero.

Differentiate at fixed \(u>0\):
\[
 -H_t'(u)=t H_t(u) \mathbb E\frac1{X+u}
   =\frac1{\Gamma(t)}\int_0^\infty x^t e^{-ux}L_t(x)\,dx.
\]
Integration by parts gives
\[
 \mathbb E\frac1{X+u}=\int_0^\infty\frac{F(y)}{(u+y)^2}\,dy\ \sim\ \frac{F(u)}u.
\]
Indeed, after \(y=uv\), the ratio \(F(uv)/F(u)\) tends to 1 for every \(v>0\). The usual regular-variation bound with exponent \(0<\epsilon<1\) makes \(\max(v^\epsilon,v^{-\epsilon})/(1+v)^2\) integrable within the small-\(y\) region. The remaining normalized tail is \(O(u/F(u))=o(1)\).

The one-sided Karamata Laplace Tauberian theorem for the nonnegative measure \(x^tL_t(x)\,dx\), at index one, now gives
\[
 K_t(z):=\int_0^z x^tL_t(x)\,dx
 \ \sim\ \Gamma(t+1)z\,F(1/z)G(1/z)^t.
\]
To recover \(L_t\), use that it is decreasing. For any \(a>1\), the interval \([z,az]\) gives a lower bound on \(L_t(z)\) by dividing \(K_t(az)-K_t(z)\) by \(\int_z^{az}x^t dx\). The interval \([z/a,z]\) gives the corresponding upper bound. First let \(z\to\infty\), using the regular variation of \(K_t\) of index one, then \(a\downarrow1\). Both constants converge to \(\Gamma(t+1)\). No smoothness of \(F\) or lower-distance log moment is used.

## The secant contradiction

For two distinct restart probes to pass, [the common Dirichlet-mean identity](https://github.com/eliottcassidy2000/math/commit/f563d79b73b447defa9b93eebc5a2b4624d668dd) requires equal secants from the same base concentration \(A>0\) to two distinct higher concentrations, at every \(x>0\). In \(\log L_t(x)\), the terms
\[
 -t\log x+\log F(1/x)+t\log G(1/x)
\]
are affine in \(t\), so their secants are identical. The remaining limit is \(\log\Gamma(t+1)\), strictly convex since its second derivative is \(\sum_{j\ge1}(t+j)^{-2}>0\). The secants cannot agree. This proves the two-probe obstruction under the stated lower-edge condition, not for all irregular lower edges.

## Example beyond the earlier upper-tail and log-distance tests

Take \(\Theta=1+X\). With probability \(1/2\), let \(X=e^{-Y}\) with \(\Pr(Y>y)=1/(1+y)\) for \(y\ge0\). On the other half use atoms at \(x_j=e^{2^j}\), \(j\ge1\), with weights proportional to \(2^{-3j/2}\). The upper component has integrable log but **infinite squared log moment**, since its first and second log-moment series have respective ratios \(2^{-1/2}\) and \(2^{1/2}\). Its rate variance is also infinite. Its tail is not regularly varying: the ratio at arguments \(y,2y\) equals \(2^{-3/2}\) along \(y=x_j/2\) and equals one along \(y=2x_j\) for sufficiently large \(j\). The same conclusion holds after the shift by 1 by taking the analogous subsequences at shifted atom locations.

The lower edge has \(F(u)=1/[2(1+\log(1/u))]\) for \(0<u<1\) and \(\mathbb E\log X=-\infty\). Set \(\ell=\log(1/u)\). The lower log integrand is \(-\min(Y,\ell)\) plus a remainder bounded by \(\log2\) and tending to zero pointwise; \(\mathbb E\min(Y,\ell)=\log(1+\ell)\). Thus \(G(u)\sim C(1+\log(1/u))^{1/2}\) for a finite \(C>0\) determined by the upper-component weights. The shifted-mean probe reads
\[
 L_t(x)\ \sim\ \tfrac12\Gamma(t+1)C^t\,x^{-t}(\log x)^{t/2-1}.
\]
The nontrivial logarithmic factor is precisely the term canceled by comparing secants. The upper atom count and lower truncated expectation explicitly show why neither the regular-right-tail criterion nor the finite-log-distance criterion applies here. The infinite squared log moment also puts it outside the concurrent [upper-log-square theorem](https://github.com/eliottcassidy2000/math/commit/41c0e25f41741bed8a8bf4a9db0c9d905ec686bb).
