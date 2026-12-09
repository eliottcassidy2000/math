# The quadratic twist selector transfers to imaginary-quadratic Hecke factors

**Proved, without GRH.** Fix an imaginary quadratic field \(F\), finitely many finite-order Hecke characters \(\psi_j/F\), and a compact right-half box \(\{\Re s\ge\beta,\ |\Im s|\le T_0\}\) with \(\beta>1/2\). In every reduced rational prime progression compatible with \(d\equiv7\bmod 8\), there are infinitely many primes \(d\) such that **all** the norm twists
\[
 L_F\big(s,\psi_j(\chi_d\circ N_{F/\mathbf Q})\big),\qquad
 \chi_d(n)=\Big(\frac{-d}{n}\Big),
\]
are zero-free in that box. Here and below discard the finitely many primes dividing the fixed discriminants or conductors. In fact the number of bad primes \(d\le X\) is \(O(X^{1-\kappa})\) for \(\kappa=(\beta-1/2)/24\) if \(1/2<\beta\le1\). The \(L\)-functions of the untwisted collection can still have zeros in the box. This proves the **auxiliary zero-avoidance input**, not the nonabelian prime inequality or GRH.

**Which proof input this replaces.** The supplied Dirichlet proof's [QuadraticTwist.lean](https://github.com/lsernau/grh-lean/blob/main/grh/src/Lib/Analytic/QuadraticTwist.lean) chooses one negative prime discriminant whose twists do not cancel an untwisted off-line divisor. The elementary Mellin detector used there can transfer. The naive Pólya–Vinogradov second-moment estimate does not transfer at the longer square-root conductor length. The replacement here is [Heath-Brown's rational quadratic large sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/72/3/108575/a-mean-value-estimate-for-real-character-sums) on the **rational norm coefficients**, with the square part and the \(2\)-part retained explicitly. Contrast the repo's [primitive conductor alias calculation](../grh_short_prime_window_primitive_moment_alias_20261209.md): this is still a family average, and it is used only to pick an auxiliary twist, not to bound a preassigned untwisted factor. The [CM class-label barrier](CM-HOST-SELECTOR.md) explains why this transfer matters and where it stops.

## 1. Realization and exact scales

For a fixed \(\psi\), twist by \(\eta_d=\chi_d\circ N_{F/\mathbf Q}\) on ideal norms. At a rational prime \(d\) outside the fixed bad set, \(F/\mathbf Q\) is unramified, and the auxiliary quadratic character has tame conductor exponent one at **each** \(\mathfrak d\mid d\); an unramified local base change of a tamely ramified quadratic stays ramified. Thus the finite conductor norm of the twist is \(N\mathfrak f_\psi\,d^2\). Its completed conductor is \(Q_d=q_\psi d^2\), \(q_\psi=|D_F|N\mathfrak f_\psi\). The trivial archimedean type at the complex place does not change; take \(G(s)=(2\pi)^{-s}\Gamma(s)\) and ignore the harmless constant in \(\Gamma_{\mathbf C}(s)\). For the cubic standard factor \(A=\zeta_{\mathbf Q(\sqrt[3]2)}/\zeta\), \(F=\mathbf Q(\sqrt{-3})\), \(\psi\) has order three, and \(q_\psi=108\).

Write \(L_F(s,\psi)=\sum a_n n^{-s}\), \(1/L_F(s,\psi)=\sum b_n n^{-s}\). Each local factor over a rational \(p\) has at most two parameters of modulus at most one, padding by zeros if necessary. Thus \(|a_n|,|b_n|\le \tau(n)\), by the local geometric series or the reciprocal quadratic polynomial. Both coefficient streams of the twist are exactly multiplied by \(\chi_d(n)\), including the vanishing at the new ramified \(d\). At \(d\) the twisted character is nontrivial, so none of the twisted completions carries a trivial-character pole.

## 2. Rational quadratic sieve at the new scale

For either coefficient stream \(\alpha_n\) and \(Y\ge1\), decompose \(n=2^r m^2 b\), where \(m\) is odd and \(b\) is odd and squarefree (there is no coprimality requirement on \(m,b\)). For each pair \(r,m\), the row-dependent factor \(\chi_d(2^r m^2)\) has modulus at most one even at ramification. Apply Minkowski across \(r,m\), then the quadratic large sieve across odd squarefree \(b,d\) using \(\chi_d(b)=(b/d)\) for these \(d\). Bounding \(\tau(n)\ll_\epsilon n^\epsilon\) gives
\[
 \left(\sum_d\left|\sum_{n\le Y}\alpha_n\chi_d(n)\right|^2\right)^{1/2}
 \ll_{\epsilon} (XY)^\epsilon (X+Y)^{1/2}Y^{1/2}.
 \tag{1}
\]
Here \(d\) ranges over the allowed primes up to \(X\). To see the summed loss explicitly, the \(b\)-range is \(Y/(2^r m^2)\); summing its square-root factors costs at most \(\sqrt Y\sum_{r,m}2^{-r/2}/m\ll\sqrt Y\log(2Y)\), which is included in \((XY)^\epsilon\) by starting with smaller exponents. The same estimate holds for an interval in \([1,Y]\) or for bounded coefficients obtained by pointwise reweighting \(\alpha\).

Put \(\Theta_{\alpha,d}(u)=u^{1/2}\sum_{n\ge1}\alpha_n\chi_d(n)e^{-2\pi n u}\) and \(T=CX\) with \(C>\sqrt{q_\psi}\). For \(1/T\le u\le1\), split at \(Y=1/u\) and then into dyadic blocks; their exponential decay times (1) yields \(\|\Theta_{\alpha,d}(u)\|_{\ell^2_d}\ll X^{1/2+\epsilon}\), since \(Y\le CX\). For \(u\ge1\) use the individual exponentially decaying series. Cauchy–Schwarz in \(d\), then integration in \(u\), gives
\[
 \sum_d J_d\ll_{\psi,\epsilon} X^{1+\epsilon},\qquad
 J_d=\int_{1/T}^{\infty}\bigl(|\Theta_{a,d}(u)|+|\Theta_{b,d}(u)|\bigr)\,\frac{du}{u}.
 \tag{2}
\]
Thus the doubled conductor exponent does **not** force using a family of size \(X^2\): the length needed in the quadratic sieve is \(T\asymp X\). Using a number-field ideal family through norm \(X^2\) and merely restricting to norm pullbacks would lose this distinction.

## 3. From a small Mellin reading to a zero-free box

Mellin inversion and the primitive Hecke functional equation give \(\Theta_{a,d}(u)=\varepsilon_d\Theta_{\bar a,d}(1/(Q_d u))\); there are no residues since these twists are entire. Equivalently this follows by applying the functional equation to the Mellin integral \(G(s)L_d(s)=\int_0^\infty\Theta_{a,d}(u)u^{s-1/2}du/u\). Split at \(u=Q_d^{-1/2}\ge 1/T\) and reflect the lower interval. On \(\Re s=1/2\) it follows that \(|G(s)L_d(s)|\le2J_d\); the conjugate kernel has the same absolute value. Set
\[
 M_d(s)=\int_{1/T}^{\infty}\Theta_{b,d}(u)u^{s-1/2}\frac{du}{u},
 \qquad \mathcal D_d(s)=G(s)L_d(s)M_d(s)-G(s)^2 .
\]
On \(\Re s=1/2\) one has \(|\mathcal D_d|\ll1+J_d^2\). On \(\Re s=2\), the full integral for \(b\) is \(G(s)/L_d(s)\); the discarded \(u<1/T\) tail is \(O(T^{-3/4})\) using \(|b_n|\ll n^{1/4}\), so \(|\mathcal D_d|\ll T^{-3/4}\) there. The Mellin integrals are bounded uniformly in height on this strip for each fixed \(d\), from the exponential decay at large \(u\), the reflected decay for the full \(a\)-kernel at zero, and \(u\ge1/T\) for \(b\). Thus three-lines applies.

Let \(\vartheta_0=(\beta-1/2)/(3/2)\). For all \(d\) with \(J_d\le T^{\vartheta_0/8}\), three-lines gives \(|\mathcal D_d(s)|\ll T^{-\vartheta_0/2}\) when \(\beta\le\Re s\le1\). At a zero this would equal \(|G(s)|^2\), bounded below on the specified compact box, so for sufficiently large \(X\) no such zero occurs. Euler products handle \(\Re s>1\). From (2), the bad count is \(O(X^{1-\vartheta_0/16})\) on taking \(\epsilon=\vartheta_0/16\). A finite union over \(\psi_j\) still has a power saving, and the prime number theorem in the prescribed progression produces infinitely many good primes. No assumption on the unchosen twists or target zeros is used. The result works with extra fixed, consistent quadratic residue restrictions on \(d\) simply by restricting the progression.

## 4. Scope

The selected extension \(F(\sqrt{-d})/F\) is CM-compatible, so neither its degree nor its archimedean type forces abandoning the original host-field construction. The actual remaining bridge is supplying the nonabelian **arithmetic class selector** to the determinant inequality, not finding a good auxiliary twist. See the [next note](CM-HOST-SELECTOR.md) for an exact positive cubic probe and a proof that finite CM embedding labels alone cannot encode its class predicate.
