# Erdős #41: the positive triple density must fail to differentiate at zero

**Necessary condition plus a continuous separation.** A stationary blow-down law for a hypothetical positive-liminf \(B_3\) set cannot give positive probability to a scenery whose positive triple convolution has a right derivative at the origin in the averaged sense. Conversely the singular scale-shell construction can have bounded triple densities that are Hölder on every compact set **away** from zero. Thus regularity of the output at each nonzero point does not meet the missing origin condition. Neither result constructs a \(B_3\) set or resolves [Erdős #41](https://conjectures.io/problems/erdos41-erdos-41).

## Stationarity makes an origin derivative rigid

Let \(\mu\) be a locally finite measure on \([0,\infty)\), with \(\mu([0,t])\asymp t^{1/3}\) for all \(t>0\), and suppose its positive and signed triple convolutions are bounded by constant multiples of Lebesgue measure. These are relaxed necessary conditions for the normalized blow-downs of a \(B_3\) set (cf. the [signed packing calculation](erdos41_stationary_crown_critical_pair_energy_20261210.md)). Write
\[
 F_\mu(t)=t^{-1}\mu^{*3}([0,t]),\qquad
 S_R\mu(E)=R^{-1/3}\mu(RE),\quad R>1.
\]
The covariance identity is \(F_{S_R\mu}(t)=F_\mu(Rt)\). For a probability law on such measures invariant under \(S_R\), the event that \(c(\mu)=\lim_{t\downarrow0}F_\mu(t)\) exists is itself invariant, and the limit is invariant there. If this event had positive probability, condition the law on it. For any fixed \(t>0\), \(F_\mu(tR^{-j})-c(\mu)\) has the same law as \(F_\mu(t)-c(\mu)\) for every \(j\); the former converges almost surely to zero. Therefore \(F_\mu(t)=c(\mu)\) almost surely for all positive rational \(t\), hence for all \(t>0\) by continuity of the cumulative convolution. The positive growth bound forces \(c(\mu)>0\), by using all three inputs in \([0,t/3]\).

It follows that \(\mu^{*3}=c(\mu)1_{[0,\infty)}\,dx\). The Laplace transform of \(\mu\) is finite and positive for positive arguments by the upper growth bound, so its cube is \(c(\mu)/s\). Uniqueness of the Laplace transform then forces
\[
 d\mu(x)=\frac{c(\mu)^{1/3}}{\Gamma(1/3)}x^{-2/3}\,dx.
\]
But this power profile has infinite signed triple mass even on the output interval \([0,1]\): take the first two inputs independently in \([r,2r]\), \(r\ge1\), and the negative input in \([a+b-1,a+b]\). The weight of such triples is bounded below by a positive constant independent of \(r\), using volume \(r^2\) and density product comparable to \(r^{-2}\). Sum over disjoint geometric crowns. This contradicts the signed bound. In particular a strategy to prove existence of that averaged origin derivative, rather than regularity off the origin, would rule out stationary critical sceneries.

## A fixed two-clock oscillation gap

Under a law invariant under **all** \(S_R\), the obstruction can be read at just two ratios. Fix uniform positive lower and upper growth constants and finite positive/signed convolution caps. If the class of invariant laws with these constants is nonempty, there is \(\epsilon>0\), depending on the constants, such that
\[
 \mathbb E\big(|F_\mu(2)-F_\mu(1)|+|F_\mu(3)-F_\mu(1)|\big)\ge\epsilon.
\]
This is a compactness gap, not an explicit numerical constant.

Indeed the measures with the prescribed growth and caps form a compact metrizable space in the vague topology. Upper growth gives local compactness of the family; the positive convolution cap bounds \(\mu(I)^3\le 3\,(\text{cap})\,|I|\) for any bounded interval \(I\), uniformly ruling out atoms and allowing the growth inequalities to pass to limits. Both convolution caps are closed: first restrict all inputs to a compact set using continuous compactly supported cutoffs, pass to a vague limit of these product measures, and then increase the cutoffs by monotone convergence. Each \(F_\mu(t)\) at fixed \(t>0\) is continuous on the class, since the positive output puts no mass on the boundary at \(t\) and its inputs are in the compact interval \([0,t]\). The dilation maps are continuous and preserve the class, so the space of invariant probability laws is compact. If the displayed minimum were zero, invariance and the covariance identity would give \(F_\mu(2t)=F_\mu(3t)=F_\mu(t)\) almost surely for each rational \(t>0\). Countability and continuity in \(t\) give these equalities for every real \(t>0\) on one full-probability event. Since \(\log 2/\log 3\) is irrational, the positive multiplicative group they generate is dense. Thus \(F_\mu\) is constant, which already contradicts the signed cap by the Laplace argument.

## How regular can the continuous countermodel be?

For every \(0<\eta<1/3\), there is a singular measure \(\mu\) with exact discrete scaling, \(\mu([0,t])\asymp t^{1/3}\), and bounded positive and signed triple densities in \(C^\eta_{\mathrm{loc}}(\mathbb R\setminus\{0\})\). The following gives an independent subtrees proof of sufficient Fourier decay and the weighted estimate for output regularity.

Choose large integer \(B\) and \(N=\lfloor B^d\rfloor\) integer digits in \([0.46B,0.54B]\), spaced by at least two. On every edge of the full \(N\)-ary digit tree put an independent smooth real jitter \(J\) supported in \([-0.01,0.01]\). Push the uniform path measure forward under the sum \(\sum_{j\ge1}(d_j+J_j)B^{-j}\) to obtain \(\sigma\). Its support \(K\subset[0.4,0.6]\) has length zero: the level-\(j\) cover consists of \(N^j\) intervals of length \(O(B^{-j})\). If two points first split at step \(j\), their distance is between \(B^{-j}\) and \(0.2B^{1-j}\), by the digit spacing and the bounded remaining tail. Thus for \(n\ge1\), a positive difference of two points of \(K\) is either at least \(B^{-n}\) or at most \(0.2B^{-n}\), according as the first split is at or before \(n\), or later. In particular
\[
 |b-c+B^{-n}a|\ge 0.2B^{-n}\quad(a,b,c\in K).
\]

Here is the Fourier estimate without a martingale-increment telescope. Split at depth \(j\), conditional on the tree through that depth, and write
\[
 \widehat\sigma(\xi)=N^{-j}\sum_{|u|=j}
   e^{-2\pi i\xi x_u}\widehat{\sigma_u}(\xi/B^j).
\]
The subtrees \(\sigma_u\) are independent replicas and each transform has modulus at most one. The mean transform at argument \(t\) decays faster than any power of \(|t|\): splitting just its first jitter gives its smooth jitter characteristic factor at argument \(t/B\), independent of the downstream path and jitters. For a fixed large frequency, choose \(j=\lfloor(1-\epsilon)\log_B|\xi|\rfloor\). Then the conditional mean on the right is \(O_A(|\xi|^{-A\epsilon})\) for every \(A\). For every \(\alpha<(1-\epsilon)(\log_B N)/2\), Hoeffding on real and imaginary parts bounds the probability of deviation exceeding \(C|\xi|^{-\alpha}\) by \(\exp(-c|\xi|^\delta)\) for some \(\delta>0\). On each dyadic frequency band, a polynomial-size net of mesh comparable to \(|\xi|^{-\alpha}\) suffices by the uniform Lipschitz bound from compact support. Union bounds and Borel–Cantelli give \(|\widehat\sigma(\xi)|\ll(1+|\xi|)^{-\alpha}\) almost surely. Taking countably many exponents gives any \(\alpha<\log_B N/2\) for one realization. In particular the theorem with any prescribed \(\eta<1/3\) is obtained by taking \(B,N\) with \(\log_B N>\eta+2/3\).

Set
\[
 \mu=\sum_{j\in\mathbb Z}B^{j/3}(D_{B^j})_*\sigma,\qquad D_r(x)=rx.
\]
This is locally finite, singular, \(S_B\)-fixed, and has the stated growth in \([0,t]\). A uniform phase modulo \(\log B\) gives a stationary law even under the full dilation flow.

For clarity, the output estimates follow from one Fourier integral. Take \(1/3<\alpha<\min(1/2,\log_B N/2)\), put \(\gamma=\alpha-1/3\), and take \(0\le\eta<2\gamma\). At three scales \(r\ge s\ge t>0\), the density of that ordered signed contribution and its \(\eta\)-Hölder seminorm (for \(\eta>0\)) are bounded respectively by
\[
 C\left(\frac{t^2}{rs}\right)^\gamma,\qquad
 C_\eta\left(\frac{t^2}{rs}\right)^\gamma t^{-\eta}.
\]
By Fourier inversion the two bounds use powers \(0\) and \(\eta\) of \(|\xi|\) in the absolute integral. Split at \(1/r,1/s,1/t\) and bound each transform factor by \(\min(1,C(u|\xi|)^{-\alpha})\) at scale \(u\). The integral with weight \(|\xi|^\eta\) is \(O(r^{-\alpha}s^{-\alpha}t^{2\alpha-1-\eta})\): the final tail converges since \(3\alpha>1+\eta\) and the earlier interval contributions are no greater. Multiplication by \((rst)^{1/3}\) gives the formula. Signs do not affect these absolute bounds.

Fix a compact output annulus away from zero. If the largest scale is unique, or repeated with the same sign, or all three scales are equal, the output magnitude is comparable to that largest scale, by \(K\subset[0.4,0.6]\) and \(B\) large. Thus there are only finitely many possible largest scales and the two lower scales sum geometrically in both estimates. The only remaining case is a pair at the same largest scale with opposite signs and one smaller positive scale \(t\). The difference gap forces the output magnitude at least \(0.2t\), so for a contribution meeting the annulus \(t\) is bounded above, while the largest \(r=s\) is bounded away from zero. For these terms \(r^{-2\gamma}t^{2\gamma-\eta}\) sums geometrically. This proves convergence in the requested Hölder norms on each annulus. At \(\eta=0\) the density bounds on a fundamental annulus propagate to every other one by exact critical dilation. No term has an atom at zero and the countable positive sum has none. Scaling the masses by a small positive constant enforces both standard \(B_3\) convolution caps if desired.

The construction is a continuous model of the relaxed inequalities, not an integer configuration. The output regularity that would distinguish stationary \(B_3\) limits from it is specifically differentiability of the *cumulative* positive triple mass at zero, or another genuinely stronger arithmetic constraint.
