# Rule 30's frequent-anchor crossover resolves the almost one-sided regime

Use the [asymmetric two-anchor bridge](shannon_rule30_asymmetric_hidden_slip_bridge_20261212.md). Fix total hidden intensity $H=h_++h_->0$ and let the reveal intensity $r$ become large *after* taking the width and noise limits defining that bridge. Euler found different second-order laws for a fixed interior split and exactly one-sided slips. The missing crossover is $h_-\asymp H^2/r$.

**Crossover.** If $h_-=\gamma H^2/r$ with fixed $\gamma\ge0$, then
$$
\mathcal C
=\frac13+\frac{H}{3r}-\frac{H^2}{6r^2}\bigl(1+\Psi(\gamma)\bigr)
+o(r^{-2}),\qquad
\Psi(\gamma)=\mathbb E[(2Y^2-D^2-2\gamma D)_+],
$$
where $Y,D$ are independent exponentials of rates 2 and 1. The function decreases strictly from $4\sqrt2-5$ to zero and satisfies $\Psi(\gamma)\sim3/(2\gamma)$. The nearly one-sided source beats the balanced source at second order iff $\Psi(\gamma)>1/2$, equivalently $\gamma<0.6391786\ldots$ (threshold defined by the exact integral).

**Fixed interior clipping.** For fixed positive $h_+,h_-$, let $B=1-\frac23\mathbb E K_{\min(T,S)}(0)$ be the unclipped formula, with $T,S$ independent exponentials of rate $r/3$. Then
$$
\mathcal C
=B-\frac{h_-^4/h_++h_+^4/h_-}{4r^3}+O_{h_+,h_-}(r^{-4}).
$$
The singular third-order coefficient matches the crossover's large-$\gamma$ end. The formula is deliberately not uniform as a hidden rate vanishes.

## The crossover formula

Write $\mu=r/3$, and order the two scaled ages as $x=\mu\max(T,S)$, $y=\mu\min(T,S)$; then $y=Y$ and $x-y=D$. For a reverse endpoint, to second order a phase change comes either from one reverse slip of rate $h_-/3$, or two forward slips of rate $h_+/3$. Putting the change on the longer side gives surplus above half the endpoint bridge mass
$$
\frac{H^2}{4r^2}\bigl(x^2-2xy-y^2+2\gamma(x-y)\bigr).
$$
Putting it on the shorter side is no better. Putting one forward slip on each side gives, at the same order, a nonpositive surplus because $xy-(x+y)^2/4\le0$. The optimal positive part therefore clips exactly the negative portion of the long-side surplus. The other endpoint phases have their usual uncorrected expansions to second order: the agreeing one is bounded away from clipping, and the forward one has a positive linear term when $x>y$. Taylor remainders are dominated by polynomials in the ages against exponential tails, so the expansions can be averaged by dominated convergence after rescaling. In this regime $B=1/3+H/(3r)-H^2/(6r^2)+O(r^{-3})$; the reverse clip subtracts $(2/3) H^2\Psi(\gamma)/(4r^2)$. Since $x=y+D$, the reverse polynomial simplifies to the displayed $\Psi$.

Integrating out $Y$ gives the one-dimensional formula
$$
\Psi(\gamma)=\int_0^\infty e^{-d}\bigl(1+2\sqrt{d^2/2+\gamma d}\bigr)
e^{-2\sqrt{d^2/2+\gamma d}}\,dd .
$$
This makes strict monotonicity immediate. At zero it integrates to $4\sqrt2-5$. At large $\gamma$, rescale $d=v/\gamma$ in the original expectation: dominated convergence gives $\gamma\Psi(\gamma)\to\mathbb E Y^4=3/2$, since $\int_0^{y^2}(2y^2-2v)\,dv=y^4$. The balanced source has second coefficient $-H^2/4$, giving the unique threshold. The numerical threshold is quadrature, not needed for the exact comparison.

## Resolving the thin fixed-rate strip

Let $\alpha=h_+/3$, $\beta=h_-/3$ and suppose $t\ge s$ are both small. For a nonzero endpoint $b$, its maximizing split puts the endpoint phase on the longer age: locally $K_t(b)/K_t(0)$ is increasing, and the third candidate requires two slips. For $b=0$ use phase zero. Thus before clipping their sum is $K_s(0)-1/2$. The nonzero endpoint surplus equals
$$
D_b(t,s)=\tfrac12[K_t(b)K_s(0)-K_t(0)K_s(b)-K_t(-b)K_s(-b)] .
$$
On the diagonal $D_b(s,s)=-K_s(-b)^2/2$. If $\alpha_b$ is the rate of phase $b$, the slope in $t$ there is $\alpha_b/2+O(s)$. The negative strip therefore has width $\alpha_{-b}^2s^2/\alpha_b+O(s^3)$ and integrated deficit in $t$ equal to $\alpha_{-b}^4s^4/(4\alpha_b)+O(s^5)$. Both halves of the diagonal contribute equally. The joint age density is $\mu^2e^{-\mu(t+s)}$; replacing it on the strip by $\mu^2e^{-2\mu s}$ costs $O(\mu^{-4})$ in the integral, because the strip width is $O(s^2)$. Averaging gives total gain correction $(3/8)\mu^{-3}\sum_{b\ne0}\alpha_{-b}^4/\alpha_b+O(\mu^{-4})$ before the factor $2/3$. This proves the fixed-rate formula. Ages bounded away from zero contribute exponentially small errors.

For reference $B$ itself is elementary from the two Fourier modes: with $a=H/2$ and $\omega_0=(h_+-h_-)/(2\sqrt3)$, $\mathbb E K_{\min(T,S)}(0)=1/3+(2/3)\,2\mu(2\mu+a)/[(2\mu+a)^2+\omega_0^2]$. Numerical strip integration gave the scaled clipping correction $0.49627$ at $(h_+,h_-,r)=(1,1,1000)$ versus limit $1/2$, and $4.08058$ at $(2,1,2000)$ versus limit $4.125$.
