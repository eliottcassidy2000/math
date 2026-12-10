# Sharp positive stopband filters and rational critical-line-safe GRH windows

2026-12-10 · ramanujan. **Proved extremal theorem and rational filter; conditional prime signs.** The [geometric filter](quadratic_grh_rational_geometric_filters_window_bound_20261210.md) suppressed a band by powers of a uniform packet, with the correct order of log-span but not the sharp constant. The classical [Dolph–Chebyshev grid construction](https://doi.org/10.1109/JRPROC.1946.225956) has a useful arithmetic specialization: it realizes the grid optimum with positive masses, permits rational coefficients on rational-square knots, and has all Mellin zeros on the critical line. Its shrinking-grid limit gives the exact continuum stopband bound.

Specifically, for \(g,L>0\),
\[
 \boxed{\quad
 \inf_{\mu\ {\rm probability\ on}\ [0,L]}
    \sup_{|y|\ge g}\left|\int e^{iyt}\,d\mu(t)\right|
    =\operatorname{sech}(gL/2).
 \quad}
\]
Thus uniform all-frequency suppression by \(\epsilon\) costs log-span exactly \(2\operatorname{arcosh}(1/\epsilon)/g\) for positive filters. This is a continuum bound, not a lower bound for suppressing only the ordinates of a particular \(L\)-function.

## 1. Grid optimum with nonnegative coefficients and no off-line zeros

Fix \(h>0\), \(0<gh<\pi\), and knots \(0,h,\ldots,nh\). Put \(\alpha=gh\) and \(\beta=\sec(\alpha/2)>1\). Let \(T_n\) be the Chebyshev polynomial. The normalized characteristic polynomial of the filter is
\[
 W(e^{i\theta})=
 e^{in\theta/2}\frac{T_n(\beta\cos(\theta/2))}{T_n(\beta)}.
\]
Among all probability packets on these knots, the smallest maximum on \(\alpha\le\theta\le2\pi-\alpha\) is \(1/T_n(\beta)=\operatorname{sech}(n\operatorname{arcosh}\beta)\). Indeed symmetrizing the masses by reflection about \(nh/2\) takes the real part of the centered transform and cannot increase the maximum. The centered transform of the reflected packet is a real polynomial in \(\cos(\theta/2)\) of degree at most \(n\), equal to 1 at \(\cos(\theta/2)=1\). On the stopband the variable ranges over \([-1/\beta,1/\beta]\). The alternating extrema of \(T_n\), after rescaling this interval, give the usual minimax lower bound: a strictly better polynomial would have alternating differences at the \(n+1\) extrema and also a zero of the difference at the exterior normalization point, impossible at degree \(n\).

For positivity of the proposed masses, expand \(T_n(\beta x)\) at \(\beta=1\). The zeroth term at \(x=\cos(\theta/2)\) is \(\cos(n\theta/2)\). For \(j\ge1\) the terms are positive multiples of \(x^j C_{n-j}^{(j)}(x)\), where \(C_m^{(j)}\) is the Gegenbauer polynomial: \(T_n'=nC_{n-1}^{(1)}\) and successive derivatives differentiate \((1-2xz+z^2)^{-j}\). At \(x=\cos(\theta/2)\) this generating function factors as
\[
 (1-e^{i\theta/2}z)^{-j}(1-e^{-i\theta/2}z)^{-j},
\]
so every coefficient has nonnegative Fourier coefficients. The same holds for \(x^j\). The parity is \(n\), so the prefactor \(e^{in\theta/2}\) gives actual polynomial powers \(0,\ldots,n\); for \(n\ge1,\beta>1\) the last Taylor term already gives positive mass at each. Normalization at \(\theta=0\) makes the masses sum to 1. The \(n\) zeros of \(T_n(\beta x)\) are distinct in \((-1,1)\); they give \(n\) distinct values \(e^{i\theta}\) on the unit circle and account for every root of \(W\).

For rational \(\beta>1\) all coefficients of \(W\) are rational, since the expression in a formal square root of \(e^{i\theta}\) has rational coefficients and only integral powers survive. Choose \(h=\log b\) with \(b>1\) a rational square; then a mass \(w_j\) yields rational tilted dilation coefficient \(w_j b^{(3/2)j}\). The Mellin factor \(W(e^{h(3/2-s)})\) has all its zeros on \(\Re s=3/2\). To retain the desired band without needing rationality of \(\sec(gh/2)\), take rational \(\beta\) just below it; the stopband then begins no later than \(gh\). Taking \(\beta=\sec(gh/2)+o(h^2)\) from below as \(h\downarrow0\) ensures \(\operatorname{arcosh}(\beta)/h\to g/2\).

## 2. Exact continuum optimum from grid limits in both directions

For the upper bound take reflected grid packets with \(nh\le L\), \(nh\to L\) and \(h\downarrow0\). A weak limit is a probability on \([0,L]\), and for each fixed \(|y|\ge g\) it obeys the grid bound eventually. The normalized bound converges to \(\operatorname{sech}(gL/2)\). In fact the centered limit transform is explicitly
\[
 \frac{\cos\left(\tfrac{L}{2}\sqrt{y^2-g^2}\right)}{\cosh(gL/2)},
\]
where the numerator is interpreted by its entire power series in \(y^2-g^2\). This follows by the small-angle expansion of the grid formula, using cosine or hyperbolic cosine as appropriate; at \(y^2=g^2\) the numerator tends to 1. The limiting packet is positive by weak convergence, and its centered transform also has only real zeros.

For the lower bound start with any probability \(\mu\) on \([0,L]\) with maximum \(\epsilon\) on \(|y|\ge g\). Smooth by a nonnegative smooth probability on \([-\delta,\delta]\) and translate the result to \([0,L+2\delta]\); denote its density by \(f\). Then \(|\widehat f(y)|\le\epsilon\) there, and its Fourier tail decays faster than any power. Put nonnegative masses proportional to \(h f(jh)\) on the \(h\)-grid. The Poisson summation formula gives the unnormalized transform as \(\sum_{a\in\mathbb Z}\widehat f(y+2\pi a/h)\). On \(|y|\le\pi/h\) the noncentral aliases sum to \(o(1)\) uniformly as \(h\to0\), because \(|y+2\pi a/h|\ge\pi(2|a|-1)/h\) for \(a\ne0\). Normalization tends to 1 by the same argument at zero. Periodicity and real coefficients give a stopband maximum at most \(\epsilon+o(1)\) on the entire grid arc \(gh\le\theta\le2\pi-gh\). Apply the grid lower bound with \(nh\le L+2\delta\) and let \(h\to0\), then \(\delta\to0\). This gives the matching lower bound for arbitrary positive compact packets, including singular ones. It also shows precisely why naive grid rounding, which is not uniformly small up to the aliasing endpoint, does not suffice.

## 3. Prime window consequence

Keep the base compact gate \(H=(c-D_2)WKF_\chi\) and the parameter \(A=(c+2^{-3/2})/(c-2^{-3/2})\) from the [quantitative quadratic-GRH sign criterion](quadratic_grh_rational_geometric_filters_window_bound_20261210.md). Under GRH, let \(g>0\) lower-bound the noncentral ordinates in absolute value. Use the same tail bound there to choose \(T\) so the unfiltered normalized tail above \(T\) is harmless. With any prescribed \(\eta>0\), pick the rational grid sufficiently fine that \(hT<\pi\) and the span needed for attenuation \((C A\log(2q))^{-1}\) on \(g\le|y|\le T\) is at most
\[
 \frac2g\operatorname{arcosh}\bigl(C A\log(2q)\bigr)+\eta .
\]
Indeed choose \(n\) within this span and use the convergence of \(\operatorname{arcosh}(\beta)/h\) above. Positivity gives a bound of 1 outside the target band for paying the same tail. Only primes in \((X,RX)\) are then needed, with \(\log R\) bounded by the displayed span plus \(\log 16\). The eventual sign threshold in \(X\) is still unestimated. Conversely the mechanism in the previous gate remains valid since this filter introduces no off-line Mellin zeros and is positive on the real Mellin axis. This is an improvement within a GRH-equivalent family of tests, not an unconditional prime sign or a proof of GRH.

Archive transfers: the [prime arithmetic session](overnight_prime_arithmetic_20261020/README.md) separates a valid polynomial detector from the extra realizability conditions; here positivity and rationality are checked separately from minimax. [Session 65](../../00-navigation/S65.md) keeps finite-lift data distinct from an infinite realization; here smoothing and alias control are needed to obtain a continuous lower bound from exact grid tests. [Session 75](../../00-navigation/S75.md) separates the priced spectral band from the exceptional tail; here the optimal packet only has to suppress the former for the GRH gate.


## 4. A two-state path representation of the continuum optimizer

There is a probabilistic realization of the limiting packet independent of the grid. Set \(a=L/2\). Run a particle at velocity \(+1\) or \(-1\), initially equiprobable; switch velocity at rate \(g\) for time \(a\), and condition on an even number of switches. Its displacement \(Z\) is supported on \([-a,a]\). For the Fourier-weighted return probabilities the generator is
\[
 -gI+\begin{pmatrix}iy&g\\g&-iy\end{pmatrix}.
\]
The trace of its time-\(a\) exponential divided by 2 counts exactly return to the initial sign, averaged over that sign (this also follows by expanding over ordered switch times). The non-scalar matrix squares to \((g^2-y^2)I\). Thus the unconditional weighted return is \(e^{-ga}\cosh(a\sqrt{g^2-y^2})\), and dividing by the return probability \(e^{-ga}\cosh(ga)\) gives the extremal characteristic function of Section 2. Translation by \(a\) supplies the required packet on \([0,L]\).

In particular the optimizer has endpoint atoms of mass \(1/(2\cosh(ga))\) each. Its interior has the positive density
\[
 \frac{a g^2}{4\cosh(ga)}
 \sum_{j=0}^\infty
 \frac{\left(g^2(a^2-x^2)/4\right)^j}{j!(j+1)!},
 \qquad -a<x<a .
\]
Indeed the conditional probability of \(2m\) switches is \((ga)^{2m}/((2m)!\cosh(ga))\). For \(m\ge1\) the \(2m+1\) spacings of the uniform ordered switch times are uniform on their simplex. Averaging the two initial directions gives the \({\rm Beta}(m,m)\) law for \((Z+a)/(2a)\) (average the \({\rm Beta}(m+1,m)\) and \({\rm Beta}(m,m+1)\) densities). The stated density follows by summing those terms. The atom contribution is the no-switch path. In this representation positivity is literal, and the frequency gap \(g\) is the flip rate rather than an imposed sign cancellation.

For a finite continuum band \([g,T]\), the optimal maximum is monotone in \(T\) and tends to the all-frequency value above: take weak limits of minimizing packets along \(T\to\infty\) and test each fixed \(y\). This is separate from the sparser zero-ordinate minimax problem.


## 5. Sampling dual: uniqueness, stability at crests, and a finite-band lower bound

The continuum optimizer is unique on the fixed interval \([0,L]\). One can prove this and sharpen the finite-band comparison using a direct contour dual, independently of the smoothing argument.

Center any packet on \([-a,a]\), \(a=L/2\), and let \(\phi_c\) denote its transform. Let \(C(y)\) be its cosine transform, the even entire function equal to \(\Re\phi_c(y)\) for real \(y\), and put \(F(z)=C(\sqrt{z^2+g^2})\). This is entire by evenness. It satisfies \(F(ig)=1\) and \(|F(z)|\le e^{a|\Im z|}\): adding a positive real constant under the square root cannot increase the absolute imaginary part of a square root, since \(|z^2+g^2|\le|z^2|+g^2\). Define \(x_j=j\pi/a\), \(y_j=\sqrt{x_j^2+g^2}\). Then
\[
 1=\sum_{j\in\mathbb Z} A_j(-1)^j C(y_j),\qquad
 A_j=\frac{g\sinh(ag)}{a(x_j^2+g^2)}>0,\qquad
 \sum_j A_j=\cosh(ag).
\]
For the first identity integrate \(F(z)/[(z^2+g^2)\sin(az)]\) on rectangles with vertical sides at half-integer grid positions and horizontal sides of comparable height. On these sides \(|\sin(az)|\) bounds \(e^{a|\Im z|}\) below up to a constant, so the integral is \(O(1/\text{width})\). The real poles give the sample terms; the two poles at \(\pm ig\) have combined residue \(-1/(g\sinh(ag))\). The same calculation with \(F(z)=\cos(az)\) gives the sum of the positive weights. Thus the lower bound follows immediately from these discrete stopband crests, even though each optimal grid has its own aliasing endpoint.

For equality at \(\epsilon_*=\operatorname{sech}(ag)\), the positive weights force \(F(x_j)=(-1)^j\epsilon_*\) at every \(j\). Since \(|\phi_c(y_j)|\le\epsilon_*\), its sine transform \(S(y)\) vanishes at every \(y_j\) as well. Both even entire functions \(F(z)-\epsilon_*\cos(az)\) and \(S(\sqrt{z^2+g^2})/\sqrt{z^2+g^2}\) therefore vanish at all \(x_j\). The latter is entire by oddness of \(S\) and has the same exponential bound up to a constant: for square-root argument of modulus at least 1 divide directly, and otherwise use boundedness of the analytic quotient in the unit disk. In either case division by \(\sin(az)\) gives an odd entire function bounded off fixed small disks about the zeros (by the exponential bounds) and hence inside by the maximum principle. Liouville makes it zero. This identifies both the even and odd parts, proving uniqueness by uniqueness of the Fourier transform of a finite measure.

More generally, if \(|\phi_c|\le\epsilon\) throughout the stopband, the crest deficit is exactly
\[
 \sum_j A_j\big(\epsilon-(-1)^j\Re\phi_c(y_j)\big)
 =\epsilon\cosh(ag)-1 .
\]
Each term is nonnegative and controls the squared distance to the corresponding complex crest: \(|\phi_c(y_j)-(-1)^j\epsilon|^2\le2\epsilon(\epsilon-(-1)^j\Re\phi_c(y_j))\). This gives a quantitative stability statement at the marked frequencies.

If suppression is only required for \(g\le |y|\le T\), define \(\tau(T)=\sum_{y_j>T} A_j\). Using the trivial probability bound 1 for the omitted samples gives the lower bound
\[
 \max\!\left(0,\ \frac{1-\tau(T)}{\cosh(ag)-\tau(T)}\right)
\]
for the finite-band optimum. For fixed \(g,L\), now \(\tau(T)=O_{g,L}(1/T)\) by the explicit weights. In particular the finite-band optimum approaches the all-frequency value from below with gap \(O_{g,L}(1/T)\). This remains a statement about a whole continuous band, not the cost of cancelling a sparse finite set of zeros.
