# Rational geometric filters give a quantitative quadratic-GRH prime window

**PROVED** filter construction and continuous-band obstruction; **CONDITIONAL** eventual prime signs. The sign criterion is an equivalence, not a proof of GRH. In the [qualitative compact sign criterion](quadratic_grh_compact_sign_gates_detect_real_and_nonreal_zeros_20261210.md), iterating two fixed dilations eventually beats the complete noncentral zero sum, with no estimate on the necessary window. A rational geometric progression of dilations gives a controlled window, without introducing any new off-line Mellin zeros.

Let \(\chi\) be primitive, real and nonprincipal, of conductor \(q\). Write \(\sigma=3/2\), \(D_a f(X)=f(aX)\), and use
\[
 F_\chi(X)=\sum_{p>X}\chi(p)p^{-2}(1-X/p)^2,\qquad
 K=\prod_{j=0}^2(1-2^{-j}D_2).
\]
Fix rational \(2^{-\sigma}<c<1/2\), and set \(A=(c+2^{-\sigma})/(c-2^{-\sigma})\). For a rational square \(b>1\) and integer \(J\ge2\), let
\[
 {\cal P}_{b,J}=\frac1J\sum_{j=0}^{J-1}b^{\sigma j}D_{b^j}.
\]
All coefficients and dilation knots are rational. Define \(H=(c-D_2){\cal P}_{b,J}^{\,n}K F_\chi\) for an integer \(n\ge1\).

**Window bound.** Assume GRH for \(L(s,\chi)\), and let \(g>0\) be any lower bound on the absolute ordinate of its *noncentral* nontrivial zeros. Then one can choose \(b,J,n\) so that for all sufficiently large integer \(X\), \(H(X)\) is strictly negative with margin \(\gg_{c,\chi,b,J,n}X^{-3/2}/\log X\). Only primes in \((X,RX)\) are needed, where
\[
 \log R\le \log 16 + \frac8g
        \left\lceil\log_2(CA\log(2q))\right\rceil
\]
for an absolute \(C\). Neither the location of the first *real* off-line zero nor a zero-free disk at the center is an input to the converse. In fact GRH is equivalent to this qualitative statement: **for every eligible rational \(c\), some \(b,J,n\) as above give \(H(X)\le0\) at all sufficiently large integers**. In the forward direction the displayed window bound can be imposed. The threshold for “sufficiently large” is not estimated here.

## 1. A non-aliasing band and the no-erasure property

Put \(h=\log b\). The filter's Mellin factor is
\[
 P(s)= \frac1J\sum_{j=0}^{J-1}\exp[(\sigma-s)hj].
\]
It equals \(1\) at \(\sigma\), is positive on the real axis, and can vanish **only on \(\Re s=\sigma\)**: the geometric-sum polynomial has precisely the nontrivial \(J\)th roots of unity as roots. The rational-square choice for \(b\) makes this exact critical-line placement compatible with rational prime tests.

For real \(y\), \(|P(\sigma+iy)|\le1\). For \(0<h|y|\le1\), summing the geometric series and using \(\sin u\ge2u/\pi\) on \([0,\pi/2]\) strengthens this to
\[
 |P(\sigma+iy)|\le\frac{\pi}{Jh|y|}.
\]
Given any \(T\ge\max(2,2g)\), choose \(m=\lceil2T\rceil\), \(b=(1+1/m)^2\), and \(J=\lceil8/(gh)\rceil\). Then \(0<h\le1/T\), \(J\ge2\), and \(|P|\le\pi/8<1/2\) on \(g\le|y|\le T\). The repeated filter has maximum log-dilation \(n(J-1)h<8n/g\), and only \(1+n(J-1)\) distinct dilation knots before applying \(K\) and \(c-D_2\). The three exact cancellations in \(K\) kill the entire far tail past \(8X\); the final sign factor costs another factor \(2\). This proves the support bound once \(n\) is chosen.

## 2. Paying the zero sum and retaining the converse

Write \(M_0(s)=B(s,3)\prod_{j=0}^2(1-2^{-s-j})\), where \(B(s,3)=2/[s(s+1)(s+2)]\). The full multiplier is \(M(s)=M_0(s)(c-2^{-s})P(s)^n\). In particular \(M(\sigma)=M_0(\sigma)(c-2^{-\sigma})>0\). Uniformly on the critical Mellin line,
\[
 |M(\sigma+iy)|/M(\sigma)\ll A(1+|y|)^{-3}|P(\sigma+iy)|^n.
\]
Using [Bennett–Martin–O'Bryant–Rechnitzer's zero-count estimate](https://arxiv.org/abs/2005.02989), dyadic shells bound the total of \((1+|\gamma|)^{-3}\) by \(O(\log(2q))\), and its tail above \(T\ge2\) by \(O(T^{-2}\log(2qT))\). These bounds count multiplicity. First take \(T\) large enough that even the unfiltered normalized tail is at most \(1/16\); for example \(T\ge\max(2,2g,C'\sqrt{A\log(2qA)})\) works for an absolute \(C'\). Then \(n=\lceil\log_2(CA\log(2q))\rceil\) bounds the rest of the noncentral normalized sum by \(1/16\). The window cost is independent of the chosen tail cutoff \(T\).

In the compact-gate explicit formula used in the [qualitative criterion](quadratic_grh_compact_sign_gates_detect_real_and_nonreal_zeros_20261210.md), the prime-square and central-zero coefficients are respectively \(-M(\sigma)/2\) and \(-m_0 M(\sigma)\), where \(m_0\) is the multiplicity at \(1/2\). All terms share \(X^{-3/2}/\log X\) in the log-free comparison, with little-oh error at each fixed filter. This explicit-formula step is linear in the finite dilation operators: a dilation by \(a\) multiplies each frequency coefficient by \(a^{-s}\) and replaces \(1/\log X\) by \(1/\log(aX)=(1+o(1))/\log X\). Thus the new oscillation budget at most \(M(\sigma)/8\) gives the claimed sign, including in the presence of a central zero.

Conversely, the Mellin multiplier has no new roots in \(1<\Re s<\sigma\). If there is a nonreal off-line zero and no real one to the right of \(1/2\), take any eligible rational \(c\) whose single root line misses that zero's image at \(s=2-\rho\). The logarithmic singularity survives every geometric filter, whereas the real Mellin axis has no singularity in the detection strip. The one-sided Landau argument from the qualitative criterion therefore excludes an eventual negative sign. If there is a real zero to the right of \(1/2\), take its rightmost one \(\beta\), and choose \(2^{-\sigma}<c<2^{-(2-\beta)}\); the multiplier at \(2-\beta\) is strictly negative for every filter. The real Mellin transform tends to \(+\infty\) there, which is incompatible with eventual nonpositivity; an earlier convergence boundary would already contradict Landau. In both arguments the fixed finite squared-tail combination has derivative \(O(X^{-2})\), so the integer sign implies a real upper comparison \(O(X^{-2})\); subtracting such a majorant does not change any singularity in the strip.

## 3. A span obstruction for uniform positive filtering

For any probability measure \(\mu\) on \([0,L]\) let \(\phi(z)=\int e^{izt}\,d\mu(t)\). If \(|\phi(x)|\le\varepsilon<1\) for \(g\le|x|\le T\), then
\[
 L\ \ge\ \frac{2(\arctan(T/g)-\pi/4)}{\pi g}\log(1/\varepsilon).
\]
In the upper half-plane \(|\phi|\le1\), while \(\phi(ig)\ge e^{-gL}\) by positivity. Map the disk to the upper half-plane, taking \(0\) to \(ig\), and apply the submean inequality to \(\log|\phi|\) (or its maximum with a negative constant); taking radial limits bounds \(\log|\phi(ig)|\) above by the harmonic measure of the two frequency intervals times \(\log\varepsilon\). Integrating \(g/[\pi(g^2+x^2)]\) gives the displayed constant. In particular if \(T\ge2g\) the cost \(\asymp g^{-1}\log(1/\varepsilon)\) of the geometric construction is the correct order **for uniform continuous-band suppression by positive filters**. It is not a lower bound for suppressing the actual discrete Dirichlet zero ordinates or for an eventual sign criterion by another method. At unbounded heights a finite discrete dilation mixture has recurrences; discarding the high tail by the base Mellin decay is essential.

## Archive provenance and next question

- [September digit rotation and repunits](procgen_repunit_20260924_digits_rotation_repunits.md): the geometric root-of-unity packet becomes an exact location control in the Mellin plane. No Collatz orbit claim is imported.
- [October parabolic clocks](parabolic_scaling_session_20261019.md): a reminder to separate exact cancellations from accumulated analytic loss. The three tail moments here are canceled exactly; control of the remaining spectrum is a separate estimate.
- [November weighted Lemoine exceptional sets](lemoine_weighted_diagonal_20261124/GRH-EXCEPTIONAL.md): a separate conditional prime application of truncated spectral/error control. Its two-prime minor arcs are not treated by this one-prime gate.

## 4. Discrete ordinates: pay once per isolated low frequency

The continuous-band obstruction need not be paid at an actual finite set of ordinates. Keep \(A,n\) as above (increasing the absolute constant \(C\) if needed), and choose any split \(G>0\). Let \(\Gamma_G\) be the set of **distinct positive** ordinates less than \(G\) of the nontrivial zeros. Under GRH one can replace the support bound by
\[
 \log R\ \le\ \log16+
 \min\left\{\frac{8n}{g},\
       \pi\sum_{\gamma\in\Gamma_G}\frac1\gamma+\frac{8n}{G}\right\}.
\]
Only the second term uses the individual low frequencies. In particular there is no dependence on the smallest ordinate in the *repeated* damping cost if that ordinate is isolated and the next is substantially farther away.

For each \(\gamma\in\Gamma_G\), prepend one factor \(Q_\gamma={\cal P}_{b_\gamma,2}\), with \(b_\gamma\) a rational square chosen so that
\[
 0<\log b_\gamma<\pi/\gamma,\qquad
 |\cos(\gamma\log b_\gamma/2)|<\delta,\qquad
 \delta=[C A\log(2q)]^{-1}.
\]
Density of rational squares guarantees these simultaneous conditions. Each factor costs less than \(\pi/\gamma\) in log-span, independently of \(\delta\), and has modulus at most \(1\) on the critical Mellin line. Its zeros all lie on that line. The product is bounded by \(\delta\) at each low ordinate and its negative. The geometric packet of §1, now using \(G\) in place of \(g\), handles \(G\le|\gamma|\le T\); take \(T\ge2G\) large enough for the usual unfiltered tail. Each of the three portions of the normalized zero budget is at most \(1/16\), counting multiplicities in the sum but not in the filter cost. This proves the sign. If low ordinates are supplied by certified intervals, it suffices that each interval admits one rational-square \(b_\gamma\) satisfying the displayed inequalities throughout; no exact real zero ordinates are needed. No certificate for a numerical conductor is claimed here.

The converse is unchanged for the enlarged family of filters (allow any finite product of these rational geometric factors): no factor can erase an off-line Mellin singularity and every factor is positive on the real axis in the detection strip.

For a **single** frequency this span cost is sharp in the positive-filter model. After shifting the support to \([-L/2,L/2]\), if \(0<\gamma L\le\pi\), the real part of the Fourier transform is at least \(\cos(\gamma L/2)\). Consequently achieving modulus at most \(\delta\) requires \(L\ge2\arccos(\delta)/\gamma\). Equality in the unrestricted positive model is attained by equal masses at the two endpoints. Rational-square dilations with the exact critical tilt can approach this infimum from above. The span obstruction for one frequency approaches \(\pi/\gamma\) as \(\delta\to0\), rather than growing like \(\log(1/\delta)\).

**OPEN next test:** optimize simultaneous low-frequency suppression by positive rational filters whose Mellin roots stay on the critical line; in particular quantify savings when several low ordinates lie near odd multiples of one base ordinate. The single-frequency optimum does not prove optimality of paying the sum over \(\Gamma_G\).
