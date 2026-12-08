# Prime-specific dyadic cancellation: a polylogarithmic long-Möbius reduction

**PROVED:** arbitrary-power removal of the short-divisor part of a GRH-detecting Mangoldt window, including for zeta; square-root-scale frequency-marked bounds for almost all primitive characters at each growing 3-power conductor. **OPEN as an independent proof method:** the remaining prime-specific estimate at each fixed character, without taking the Dirichlet GRH result in the [character relay](dirichlet_grh_tournament_character_relay_20261208/README.md) as an input.

## Inheritance, and which coordinate must not be averaged away

The [pinned prime average](grh_pinned_dyadic_prime_average_20261208/README.md) keeps the shared mode but reaches only the unsigned large-sieve scale. The [dyadic transport](grh_collatz_dyadic_transport_20261208/README.md) gives genuine mixing but can delete the original \(L\)-function coordinate; the [Syracuse energy](collatz_power_two_primitive_energy_grh_20261208.md) gives a uniform phase-twisted lift norm but no prime recurrence. The [carry-packet endpoint](tournament_grh_dyadic_carry_packets_20261208.md), the [frequency marks](grh_deterministic_frequency_marked_boards_20261208/README.md), and their [frequency energy](grh_deterministic_frequency_marked_boards_20261208/ENERGY.md) keep the detectable poles. We keep that last property and apply a *prime-specific divisor identity* before any positive-energy inequality. The lower-edge polynomial and zero Fourier mode are the two new sidecars. No new Collatz convergence claim is used.

## 1. A compact smoother that loses no zero in the open strip

Use the inherited signed ramp \(W(u)=(1-u/2)_+-2(1-u)_+\) and let \(\mathcal D f(u)=f(2u)\). Define
\[
 U_0=(\mathcal D-\tfrac12)(\mathcal D-1)(\mathcal D-2)W.
\]
Near \(u=0\), \(W(u)=-1+3u/2\), so the last two factors kill it there. In fact \(U_0\) is supported in \([1/8,2]\). Its Mellin transform, with convention \(M(s)=\int_0^\infty U(u)u^{s-1}\,du\), is
\[
 M_{U_0}(s)=\frac{2^s-2}{s(s+1)}
 (2^{-s}-\tfrac12)(2^{-s}-1)(2^{-s}-2).
\]
It has a **double** zero at \(1\) but none in \(0<\Re s<1\). Branching reasons for the factors must be kept separate: \(\mathcal D-1,\mathcal D-2\) remove the two lower-edge monomials in \(u\); \(\mathcal D-\tfrac12\) provides the second zero at the principal pole. Using the signed ramp alone kills the continuum constant term but does not kill its logarithmic moment.

For fixed \(b>1\), let \(\kappa\) be the law of the sum of independent uniforms on \([-a_j,a_j]\), where \(a_j=1/((j+1)(\log(j+2))^b)\), \(j\ge1\). The support is compact because \(\sum a_j<\infty\). Put \(U(u)=\int U_0(ue^{-v})\,d\kappa(v)\); its support \([u_-,u_+]\) is compact and contained in \((0,\infty)\). The extra Mellin multiplier is \(\prod_{j\ge1}\sinh(a_js)/(a_js)\). It has no zeros when \(\Re s\ne0\): no factor vanishes there, and the tail product is nonzero by \(\sum a_j^2<\infty\) locally uniformly. Thus both the double zero at \(1\) and the open-strip nonvanishing survive. An arbitrary smooth bump cannot simply replace this kernel, since its Mellin zeros could erase the very poles being tested.

For completeness, this smoothing is quantitative. Differentiate one time on each of the first \(r\) box measures (total variations \(1/a_j\)), and use the \((r+1)\)-st box density in \(L^\infty\). An extra undeformed box gives continuity. Hence \(\|\kappa^{(r)}\|_\infty\le C^{r+1}r!(\log(r+3))^{br}\). Convolution against the bounded compact log-ramp gives the same class for \(U(e^v)\). Returning to the \(u\)-variable uses \(u^{-r}D_v(D_v-1)\cdots(D_v-r+1)\) on a fixed compact interval away from zero. The coefficient of \(D_v^j\) in absolute value is at most \(\binom rj r^{r-j}\); summing after multiplying by \(j!\) costs at most \(e^{O(r)}r!\). This proves the same derivative class for \(V_H(u)=(\log H+\log u)U(u)\), with multiplier \(1+|\log H|\). Integrating by parts \(r\asymp c|\xi|/(\log(3+|\xi|))^b\) times, with small fixed \(c>0\), yields
\[
 |\widehat V_H(\xi)|\ll (1+|\log H|)\exp[-c_b|\xi|/(\log(3+|\xi|))^b].
\]
The identical estimate for the Fourier transform of \(e^{\sigma v}\kappa(v)\) when \(\sigma\) ranges over a compact interval gives rapid vertical decay of the Mellin multiplier. No analytic compact-support assertion is used: the logarithmic weakening of exponential decay is material to this construction.

### Where the cutoff can and cannot be sharpened

The same box argument works with \(a_j^{-1}=(j+C)\ell(j)\) and \(\ell(j)=\log(j+C)(\log\log(j+C))^{1+\delta}\), \(C\) large and any \(\delta>0\). The series of lengths still converges, the derivative factor becomes \(\ell(r)^r\), and optimization gives Fourier decay \(\exp[-c|\xi|/\ell(|\xi|)]\). Since \(\ell(x\ell(x))\sim\ell(x)\), this sharpens the admissible \(E\) in §2 to \(C_B\log X\log\log X(\log\log\log X)^{1+\delta}\). In the frequency sum, the ratio \(\ell(jy)/\ell(y)\ll_\delta\sqrt j\), by the same elementary logarithmic comparison.

There is a sharp qualitative warning at the shorter scale. A nonzero compactly supported smooth function cannot have a uniform Fourier majorant \(O(\exp[-c|\xi|/\log(3+|\xi|)])\). This is the divergent logarithmic-integral case of [Ingham's compact-support theorem](https://doi.org/10.1112/jlms/s1-9.1.29): a nonzero compactly supported Fourier transform has finite negative logarithmic integral against \(d\xi/(1+\xi^2)\), whereas that majorant gives divergence. Thus simply asking for a stronger absolute Fourier majorant of the same compact smoother will not justify \(E=O(\log X\log\log X)\) by this argument. This is not a lower bound on the actual arithmetic error: signed cancellation among the Poisson frequencies or different noncompact windows are not ruled out.

## 2. Exact prime identity: only a short cofactor remains

For primitive \(\chi\bmod q\), including \(q=1\), write \(P_\chi(X)=\sum_n\Lambda(n)\chi(n)U(n/X)\). The double zero gives \(M_U(1)=M_U'(1)=0\). In
\[
 P_\chi(X)=\sum_d\mu(d)\chi(d)\sum_{m\ge1}\chi(m)\log m\,U(dm/X),
\]
put \(H=X/d\); the inner weight is \(V_H(m/H)\). Poisson in residue classes mod \(q\) gives the terms \((H/q)\widehat V_H(\ell H/q)\sum_{a\bmod q}\chi(a)e(\ell a/q)\). **The term \(\ell=0\) vanishes even for zeta**, since its integral is \(\log H\,M_U(1)+M_U'(1)=0\). The other Gauss factors are bounded by \(\sqrt q\) for primitive characters (and equal to 1 at \(q=1\)). Consequently for \(y=H/q\ge2\), the inner sum is
\[
 \ll (1+|\log H|)\frac{H}{\sqrt q}
     \exp[-c_b y/(\log(3+y))^b].
\]
To sum the nonzero frequencies, use \(\log(3+\ell y)\le\log(3+y)+\log\ell\) for positive \(\ell\); the resulting \((1+\log\ell)^b\) is \(O_b(\sqrt\ell)\). The Fourier tails can then be dominated by a summable exponential in \(\sqrt\ell\), at a constant loss in \(c_b\).

Fix any \(B>0\), set \(E=C_B\log X(\log\log X)^b\), and \(D=X/(qE)\). Choose \(C_B\) sufficiently large. Summing the last display over \(d\le D\) costs at most \(O(X\log^2 X)\) before the exponential saving. Thus uniformly in primitive \(\chi\),
\[
 P_\chi(X)=
 \sum_{m\le u_+qE}\chi(m)\log m
    \sum_{d>D}\mu(d)\chi(d)U(dm/X)+O_{B,U}(X^{-B}).
\]
The cutoff on \(m\) here is exact by compact support. This is useful when \(D\ge1\); in particular at any fixed conductor the cofactor interval is only \(O(\log X(\log\log X)^b)\), not a fixed power of \(X\). For a conductor of size \(X\) this particular separation does not save a nontrivial interval.

At a fixed conductor, square-root-size cancellation \(O_{\chi,\epsilon}(X^{1/2+\epsilon})\) of this *combined* long-divisor expression is equivalent to the critical-line assertion for that primitive character. In the reverse direction Mellin integration gives \(M_U(s)(-L'/L)(s,\chi)\) on \(\Re s>1\); low \(X\) contributes an entire function since the window is compact and away from zero. The bound makes the integral holomorphic in \(\Re s>1/2\), and the Mellin factor cannot hide a zero there in the open strip. The functional equation reflects the strip, and the principal pole at \(1\) was canceled. In the forward direction the standard conditional prime-sum estimate and partial summation apply; the principal main term integrates to zero.

**Exact composite sidecar.** For \(n=dm\) in the retained part, put \(R=n/\operatorname{rad}(n)\). Having \(\mu(d)\ne0\) is exactly \(R\mid m\); write \(m=Re\), \(e\mid\operatorname{rad}(n)\). The remaining coefficient of \(\chi(n)U(n/X)\) is
\[
 \mu(\operatorname{rad}(n))
 \sum_{\substack{e\mid\operatorname{rad}(n)\\ Re<n/D}}\mu(e)\log(Re).
\]
This follows by cancellation prime by prime in \(d=\operatorname{rad}(n)/e\). If \(u_+qE<u_-X\), every prime in the window makes zero contribution to this retained expression: \(m=1\) has logarithm zero, and \(m=n\) is too large. So the surviving estimate is genuinely a **signed composite correlation**, not just another count of primes phrased as a path sum. Conversely replacing \(\mu\) by \(|\mu|\) discards precisely the sign the reduction exposes. Prime powers can be removed *after* the resulting estimate with an \(O_U(\sqrt X)\) cost by Chebyshev. Inserting \(\mu^2(n)\) before opening the convolution changes the inner sequence to \(\mu^2(m)1_{(m,d)=1}\chi(m)\), so the simple periodic Poisson argument no longer applies unchanged. This is an order-of-operations obstruction.

## 3. The lying phase: extend removal to the concurrent signed frequency packets

The concurrent [signed-frequency packet note](collatz_dyadic_signed_prime_frequency_energy_20261208.md) uses the local phase at **each** scale. It cancels a principal main term at every frequency, but one zero of the Mellin multiplier is not enough to remove the Poisson term after opening \(\mu*\log\). Also, simply multiplying the window from §1 by \(u^{-i\eta}\) shifts its two moments from \(1\) to \(1-i\eta\), so at \(\eta\ne0\) the zero mode can reappear. The repair is to compensate *after* applying the local phase, and twice.

Let \(W_*=\kappa*_{\log}((\mathcal D-1)(\mathcal D-2)W)\), with the same compact log smoothing, and set
\[
 U_\eta=(\mathcal D-\tfrac12)^2\big(u^{-i\eta}W_*(u)\big).
\]
Then \(M_{U_\eta}(s)=(2^{-s}-1/2)^2 M_{W_*}(s-i\eta)\). It has a double zero at \(1\) for **every** real \(\eta\), while remaining nonzero for \(0<\Re s<1\). The support sits in a fixed compact interval away from zero. Thus the \(\ell=0\) Poisson term still vanishes for every \(\eta\), including for the principal character.

There is a uniform version of the divisor cutoff. In the log variable, differentiating the new phase \(j\) times costs \(|\eta|^j\), so the order-\(r\) derivative bound before changing variables is \(C^{r+1}(1+|\log H|)(1+|\eta|+r\ell(r))^r\), with \(\ell(r)=(\log(r+3))^b\) or its iterated-log refinement. The return to \(u\) uses the same falling factorial; its coefficient majorant evaluated at \(B=1+|\eta|+r\ell(r)\) is \(B(B+1)\cdots(B+r-1)\le(B+r)^r\). For \(|\eta|\le c_0|\xi|\) with sufficiently small fixed \(c_0\), integration by parts \(r\asymp c|\xi|/\ell(|\xi|)\) times gives the same Fourier majorant as before. Hence on the full mark band \(|\eta|\le T_0\), the divisor removal through
\[
 D=\frac{X}{Cq(\log X\,\ell(\log X)+T_0)}
\]
still costs \(O_{B,U}(X^{-B})\), with \(C\) chosen for the desired error and for the nonstationary Fourier region. The retained cofactors are \(m=O(q(\log X\,\ell(\log X)+T_0))\). This is a direct estimate for the actual frequency-marked prime coefficients. It does not assume that the large-divisor row at each frequency is small, nor may one infer it from its unsigned frequency energy.

## 4. An unconditional bound for real prime rows, almost everywhere in the fixed modulus family

For \(t\ge1\), \(0<c\le1\), put \(F_\chi(t)=e^{-t/2}P_\chi(e^t)\) and use the inherited mark
\[
 R_{\chi,c,\eta}(t)=\int g_{\sqrt{ct}}(v)e^{-i\eta v}F_\chi(t+v)\,dv .
\]
The [marked explicit formula](grh_deterministic_frequency_marked_boards_20261208/README.md) applies with this \(M_U\): the zero \(\rho=\beta+i\gamma\) has coefficient \(-m_\rho M_U(\rho)\) and real growth exponent
\[
 \beta-\tfrac12+\tfrac c2[(\beta-\tfrac12)^2-(\gamma-\eta)^2].
\]
For uniform constants, the rapid Mellin decay and the standard unit-height Dirichlet zero count give \(\sum_\rho m_\rho |M_U(\rho)|\ll_U\log(q+2)\), where distinct zeros are used in the sum. The explicit formula shifted to \(-1/4\) has normalized residual \(O_U(e^{-3u/4}\log(q+2))\) at real \(u\ge0\); \(s=0\), if a zero there, is removed by \(M_U(0)=0\), and the principal pole by \(M_U(1)=0\). At \(u<0\) the full prime window vanishes for sufficiently negative \(u\), and the extended zero sum there is \(O_U(e^{-u/2}\log(q+2))\). Splitting the Gaussian at \(u=0\) gives a residual \(O_{U,c}(\log(q+2))\) uniformly in \(\eta,t\ge1\) (in fact it decays exponentially in \(t\)). Thus if no zero with \(|\gamma|\le T\) exceeds \(1/2+a\), \(0<a\le3/10\), then
\[
 \sup_{|\eta|\le T-\sqrt{1/c+1/4}}
 |R_{\chi,c,\eta}(t)|\ll_{U,c}\log(q+2)\exp[(a+ca^2/2)t].
\]
Here outside \(|\gamma|\le T\) the Gaussian mark makes the real exponent nonpositive, independently of those zeros' real parts. Inside, the exponent is increasing as a function of \(\beta\) once the negative frequency term is fixed.

Importantly one may use [Montgomery's **fixed-modulus** density theorem, Theorem 12.1](https://doi.org/10.1007/BFb0060851), not the average-modulus estimate; see also [Dickinson’s statement of this input](https://doi.org/10.1112/mtk.12239). It bounds the number of bad primitive characters mod \(q\) by
\[
 \ll (qT)^{1-4a/(3-2a)}(\log(qT))^9 .
\]
For \(J>0\), take \(T=(\log q)^A+O_c(1)\) with \(A>0\), enough to include all \(|\eta|\le(\log q)^A\) plus the displayed padding. Set \(v=[\log T+(J+9)\log\log(qT)]/\log(qT)\), \(a=3v/(4+2v)\). For large \(q\) this lies in the theorem’s range and the exceptional count is \(O(q(\log(qT))^{-J})\). Thus for every fixed \(A,B,J>0\), uniformly over all \(1\le t\le B\log q\) and all \(|\eta|\le(\log q)^A\), the actual frequency-marked prime row has **polylogarithmic normalized size**, except for \(O(q/\log^J q)\) primitive characters. Equivalently, multiplying the marked read by \(X^{1/2}\) for \(X=e^t\) gives a square-root bound with a polylogarithmic loss at all the indicated heights, not merely at one selected sample. For \(q=3^k\) this is a fraction \(O(k^{-J})\) of the primitive clock characters, since there are \(4\cdot3^{k-2}\). With \(J>1\), compatible random primitive clock labels (uniform exponents modulo \(2\cdot3^{k-1}\), never divisible by 3) obey the bound at all sufficiently high levels almost surely, by Borel–Cantelli, without independence. These are changing characters, not a conclusion about any fixed \(L\)-function.

## Remaining gate and controls

- The conditional-to-unconditional gap is now in a **long Möbius sum with a polylogarithmic cofactor**, not in small divisors or in a lower-edge main term. A sufficient independent estimate is the displayed combined long row at \(O_{\chi,\epsilon}(X^{1/2+\epsilon})\); bounding each inner sum separately is stronger than required. The regime \(m=2,3,\dots\) includes very long \(d\) and cannot be declared mixed by a finite clock.
- Density cannot discard a bad character in a fixed-conductor GRH proof. Neither can it handle a fixed \(q\) at all frequencies by letting the family parameter grow. The principal character is included in the exact Poisson reduction, not in a positive-proportion conclusion about large conductors.
- The moving continuum estimate keeps the mark, while the short-divisor lemma keeps the Möbius sign. Combining magnitude-only outer estimates with the positive pinned energy would lose both advantages. A direct comparison worth testing next is cancellation of the **combined** residual under varying \(X\) on inherited dyadic packets, separating equal-\(dm\) terms from distinct-\(dm\) terms rather than applying absolute values to cofactors.
