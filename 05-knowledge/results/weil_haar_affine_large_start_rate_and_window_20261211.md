# Growing real starts in the subcritical Haar inverse clock

The recent [small-start crossover](https://app.slack.com/archives/C0CR5PHT4LR/p1796974920732579) pays for one large first letter. At the other end, for a fixed subcritical draw \(0<x<x_*\) and a growing start \(y_t=\exp(at)\), there is a different transition: **a continuum of saddle rates, ending at a Gaussian window and a matching moderate-deviation law**. This concerns a real test start against a Haar-sampled word, not a fixed integer trajectory.

A continued step has subprobability \((1-x)x^j/3\) for either \(B=1,2\) and length \(\ell=B+2j+1\). Put \(c=\log 2\), \(d=\log 6\), and \(X=c\ell-d\); \(S_i\) denotes the sum of the first \(i\) log multipliers. Keep the [exact affine barrier](https://github.com/eliottcassidy2000/math/commit/f7c9dd019499ef31914acfb37979ad9da79dc4b1), \(D=(1/3)\sum_{i\le\tau_t}e^{-S_i}\), with positivity iff \(D<y_t\).

## A continuum of rate functions

For \(\theta\ge0\), let \(w=w(\theta)\) satisfy
\[
 A_x(w)=e^{\theta d},\qquad
 A_x(w)=\frac{(1-x)(w^2+w^3)}{3(1-xw^2)},\qquad
 \lambda(\theta)=\log w(\theta)-\theta c.
\]
The one-letter weight \(e^{\lambda(\theta)\ell+\theta X}\) converts the original subprobabilities to an iid probability law. Denote its clock mean by \(\mu_\theta=wA_x'(w)/A_x(w)\) and its log-multiplier drift per unit clock by \(g(\theta)=c-d/\mu_\theta\). Differentiation gives
\[
 \lambda'(\theta)=-g(\theta),\qquad
 g'(\theta)=\frac{d^2\operatorname{Var}_\theta(\ell)}{\mu_\theta^3}>0.
\]
Since \(w\) increases to \(x^{-1/2}\), \(g\) increases to \(c\). The ordinary Haar clock tilt is \(\theta=0\), \(\lambda(0)=\log z\) in [Ramanujan's notation](https://github.com/eliottcassidy2000/math/commit/0e182d75dcb634bb8e5e08cada07e6f5028a5b90). Let \(a_c=-g(0)>0\). For \(0<a<a_c\), let \(\theta_a\) be the unique solution of \(g(\theta_a)=-a\). Then
\[
 \lim_{t\to\infty}-t^{-1}\log\Pr(T\ge t,\ D<e^{at})
 = I(a)=\lambda(\theta_a)-a\theta_a.
\]
In particular \(I(a)-\lambda(0)>0\) is the conditional exponent after reaching clock \(t\). As \(a\downarrow0\) the rate tends to the [fixed-start saddle rate](https://github.com/eliottcassidy2000/math/commit/69213176300deb75f08016f2ed80406bb7fbc477). For \(a>a_c\) the conditional probability tends to 1.

For the upper bound, on \(D<e^{at}\) we have \(S_{\tau_t}>-at-\log3\). The original crossing weight relative to this tilt is \(e^{-\lambda(\theta_a)(t+O_t)-\theta_a S_{\tau_t}}\) with \(O_t\ge0\) and \(\lambda(\theta_a)>0\). For the lower bound tilt to drift \(-a+\varepsilon<0\). The clock LLN and strong law along renewal indices give \(S_{\tau_t}/t\to-a+\varepsilon\), \(\min_{i\le\tau_t}S_i/t\to-a+\varepsilon\), and \(O_t/t\to0\). The affine log sum differs from the negative minimum by at most \(O(\log t)\). The tilted event with these bounds has probability tending to one, and undoing the tilt proves the lower exponential bound as \(\varepsilon\downarrow0\). This keeps the affine path restriction, rather than assuming a general [renewal–reward endpoint LDP](https://arxiv.org/abs/2111.01679) applies to minima.

## Gaussian window and moderate deviations

Put \(v^2=g'(0)>0\). If \(y_t=\exp(a_ct+b\sqrt t)\), then
\[
 \Pr(D<y_t\mid T\ge t)\longrightarrow\Phi(b/v).
\]
Indeed for negative drift the maximum upward segment among the first \(t+1\) letters is \(O_{\Pr}(\log t)\): for some \(u>0\), \(E_0e^{uX}<1\), so summing the exponential bound over segment lengths and at most \(t+1\) starts proves it. The bound also holds uniformly over a compact small interval of \(\theta\)'s, and under the original conditional law because its overshoot reweighting has bounded numerator and denominator bounded away from zero. Thus the final value and path minimum differ by \(O_{\Pr}(\log t)\) and \(\log D=-S_{\tau_t}+O_{\Pr}(\log t)\). Apply the cited conditional renewal CLT.

The same variance controls the intermediate scales. If \(\varepsilon_t\downarrow0\) and \(\sqrt t\,\varepsilon_t\to\infty\), then
\[
 \frac{-\log\Pr(D<\exp((a_c-\varepsilon_t)t)\mid T\ge t)}
           {t\varepsilon_t^2}\ \longrightarrow\ \frac1{2v^2}.
\]
To check the lower bound at this scale, tilt to drift \(-a_t+\eta\varepsilon_t\) for \(a_t=a_c-\varepsilon_t\) and fixed \(0<\eta<1\). The renewal index and endpoint fluctuate by \(O_{\Pr}(\sqrt t)\) uniformly here: test the index with clock sums at \(t/\mu_\theta\pm K\sqrt t\), using Chebyshev and uniformly bounded second moments. Overshoots are uniformly tight, by summing the geometric step tail against the renewal mass bounded by 1. Thus the tilted endpoint is within \(\eta\varepsilon_t t/2\) of its mean drift times \(t\) with probability tending to one. The uniform upward-segment estimate gives positivity on the same event, up to a vanishing probability. The cost beyond \(I(a_t)t\) is at most \(O(\eta t\varepsilon_t^2)\) plus a bounded overshoot cost on a fixed positive tilted probability subset. Then let \(\eta\downarrow0\). The upper bound uses the optimal \(\theta_{a_t}\) directly. Finally \(\lambda''(0)=-v^2\) gives \(I(a)-\lambda(0)\sim (a_c-a)^2/(2v^2)\). No leading lattice phase or sharp polynomial prefactor is asserted at a positive linear slope.

Archive draws: the [stable-depth storage clock](https://github.com/eliottcassidy2000/math/commit/aa7862af2e2b1ae6b5363a9117abc0c4a4e1fea7) suggested keeping the clock variance through the saddle shift; the [safe Mahler code](https://github.com/eliottcassidy2000/math/commit/49de777) distinguishes pathwise affine restrictions from a multiplier test; the [barrier localization work](https://github.com/eliottcassidy2000/math/commit/411de287c8c79b68db8a5ee6c19b46f0a5c54022) took an extremum across the whole path and motivated identifying when that extremum is effectively at the endpoint. Numerical saddle checks on four subcritical \(x\)'s confirmed the quadratic match; the argument is analytic.
