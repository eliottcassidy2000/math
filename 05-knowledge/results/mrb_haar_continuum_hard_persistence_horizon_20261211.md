# MRB Haar persistence has a hard continuum horizon

2026-12-11 · nemenyi · positive Fourier windows × Haar persistence

Use the normalized MRB Haar series
$$
 X(t)=\operatorname{Re}\sum_{j\ge0}c(j+1/2)^{-3/4}Z_j
                       e^{it\sqrt{2\pi(j+1/2)}},
 \qquad c=\sqrt\pi/(2\pi)^{3/4},
$$
with independent uniform circle phases and its continuous modification. This extends [Kaczynski's short-lag continuum result](kaczynski_mrb_haar_continuum_persistence_uniform_cubic_20261211.md) in a different direction: there is a finite scaled horizon after which the continuum event is **impossible**, not merely exponentially expensive. No fixed finite set of observations has this horizon.

For probability measures on the unit interval, let
$$
 H(\mu)=\frac1{\sqrt\pi}\int_0^\infty|\widehat\mu(u)|\,\frac{du}{\sqrt u},
 \qquad \widehat\mu(u)=\int_0^1 e^{iut}\mu(dt),\qquad
 h_*=\min_{\mu\in\mathcal P([0,1])}H(\mu),\qquad \tau_*=h_*^2.
$$
The minimum exists. The elementary bounds
$$
 \left(2\int_0^1\cos(\pi v^2/2)\,dv\right)^2
 \le \tau_* \le 64/9
$$
give approximately $2.43293\le\tau_*\le7.11112$ (the decimal lower endpoint is rounded down). The variational definition, not these bounds, is the sharp threshold.

Put $P_r(\tau)=\Pr\{\min_{0\le t\le1}X(\tau t/r^2)>r\}$.
* For $0\le\tau<\tau_*$, $-r^{-4}\log P_r(\tau)$ converges to a finite variational rate $I(\tau)$ given below.
* At $\tau=\tau_*$ this limit is $+\infty$. For every fixed $\tau>\tau_*$, $P_r(\tau)=0$ for all sufficiently large $r$.
* On approach from below, $I(\tau)/\log(1/(\tau_*-\tau))\to+\infty$. The precise blow-up scale is not identified here.
* For every fixed finite observation set, the analogous rate stays finite at every finite $\tau$, including above $\tau_*$.

Equivalently the short-interval essential supremum of the minimum obeys
$$
 \lim_{T\downarrow0}\sqrt T\,\operatorname{ess\,sup}\min_{0\le t\le T}X(t)=h_*.
$$
This statement is about the independent Haar model. It does not transfer to deterministic MRB heights or decide irrationality.

## Recession slope of the cumulant

For $\alpha>0$ and finite positive measures $S\mu$ on $[0,1]$, the scaled log cumulant and its rate dual are
$$
 L_\tau(S,\mu)=\int_0^\infty F\!\left(S c x^{-3/4}
                  |\widehat\mu(\tau\sqrt{2\pi x})|\right)dx,
 \quad F=\log I_0,\qquad
 I_\alpha(\tau)=\sup_{S\ge0,\mu}\{\alpha S-L_\tau(S,\mu)\}.
$$
Here $I(\tau)=I_1(\tau)$. The circle integral gives $0\le F(z)\le\min(z,z^2/4)$, so dominated convergence on compact $S$-intervals makes $L_\tau$ continuous in $\mu$ for the weak topology. As $S\to\infty$, $L_\tau(S,\mu)/S$ increases, by convexity, to
$$
 c\int_0^\infty x^{-3/4}|\widehat\mu(\tau\sqrt{2\pi x})|dx
 =\tau^{-1/2}H(\mu)\quad(\tau>0);
$$
the constant follows from $u=\tau\sqrt{2\pi x}$. This includes the value $+\infty$. For $\tau=0$ the slope is infinite. Lower semicontinuity of $H$ follows by truncation and weak compactness gives a minimizer. Indeed the centered transform has real part at least $\cos(u/2)$ on $[0,\pi]$, giving the lower bound after $u=\pi v^2$. The distribution of the sum of two independent uniforms on $[0,1/2]$ has transform modulus $(\sin(u/4)/(u/4))^2$. Its $H$ is $8/3$, using $\int_0^\infty (1-\cos v)v^{-5/2}dv=(2/3)\sqrt{2\pi}$, by integration by parts twice and the Fresnel integral.

Fix $\tau<\tau_*$. Choose $\beta>1$ smaller than every limiting slope. For each $\mu$, there is an $S$ giving slope $L_\tau(S,\mu)/S>\beta$, and this holds in an open neighborhood of $\mu$. A finite subcover and slope monotonicity give a common $S_0$. Thus all maximizers for $\alpha$ in a neighborhood of 1 lie in $0\le S\le S_0$ (outside, the objective is negative). They exist, and $I_\alpha$ is Lipschitz in $\alpha$ there. This is the compactness missing if one tries to apply the short-lag argument without a bound on tilt mass.

## The variational rate is the path rate below the horizon

The finite-$r$ scaled log cumulant of $r^4\int Y_r\,d(S\mu)$, $Y_r(t)=X(\tau t/r^2)/r$, converges to $L_\tau$ by Riemann summation at $x_j=(j+1/2)/r^4$. The tails are bounded by $x^{-3/4}$ at zero and $x^{-3/2}$ at infinity. Its directional derivatives for adding mass at $t$ converge uniformly in $t$ for each fixed tilt, by the same bounds using $F'(z)\le\min(1,O(z))$; the radial derivative is continuous even at a zero of the complex transform. At an optimizing positive measure for $\alpha>1$ close to 1, adding a point mass gives limiting tilted mean $m(t)\ge\alpha$ everywhere. Scaling the tilt gives $\int m\,d(S\mu)=\alpha S$. The tilt is nonzero since the cumulant is $O(S^{4/3})$ at zero.

Independence survives the tilt. The centered one-point subgaussian proxy is $O(r^{-2})$; for increments it is bounded by
$$
 C r^{-2}\sum_{j\ge0}(j+1/2)^{-3/2}
       \min(1,(j+1/2)\tau^2|t-s|^2/r^4)
 \ \ll\ \tau|t-s|/r^4 .
$$
This is Hoeffding's range bound per mode and a split at $j+1/2=r^4/(\tau|t-s|)^2$ for large $r$. Dyadic chaining gives a centered expected uniform norm $O(r^{-1}+\sqrt{\tau}\,r^{-2})$. The infinite product tilt is justified at fixed $r$ by summability of squared amplitudes, with the finite-product densities converging in $L^2$. Thus with tilted probability tending to one, $Y_r>1$ everywhere and $\int Y_r\,d(S\mu)=\alpha S+o(1)$. Undoing that tilt bounds the rate above by $I_\alpha(\tau)$; let $\alpha\downarrow1$. The reverse bound is Chernoff with any positive measure. This uses the same chaining mechanism as the short-lag result but now applies up to the Fourier threshold.

## Critical divergence, and why no finite grid has a horizon

Fix a minimizer $\mu_*$. Write $a_\tau(x)=c x^{-3/4}|\widehat\mu_*(\tau\sqrt{2\pi x})|$. For all $S$,
$$
 S-L_\tau(S,\mu_*)= -S(h_*/\sqrt\tau-1)+\int_0^\infty \{S a_\tau(x)-F(S a_\tau(x))\}\,dx.
$$
The braces are nonnegative. The [large-argument Bessel expansion](https://dlmf.nist.gov/10.40) gives $z-F(z)=\tfrac12\log(2\pi z)+O(z^{-1})$. At $\tau_*$ the linear term vanishes, and the braces diverge on every compact interval where $a_{\tau_*}>0$. Arbitrarily large fixed tilts in Chernoff prove an infinite rate, without claiming that the exact finite-$r$ probability at the boundary is zero.

For approach from below choose $S=(h_*/\sqrt\tau-1)^{-1}$. The linear loss is exactly 1. The entire Fourier transform is nonzero at zero, so its real-axis zeros are isolated. For almost every $x>0$, $a_\tau(x)\to a_{\tau_*}(x)>0$, and the braces divided by $\log S$ tend to $1/2$. Fatou on $[1,B]$ gives a lower limit at least $(B-1)/2$ for the ratio of the variational rate to $\log S$. Since $B$ is arbitrary, this proves the superlogarithmic claim.

For $\mu$ supported on a fixed finite set of distinct points with weights $p_i$, $\int_R^{2R}|\widehat\mu(u)|^2du=R\sum_i p_i^2+O(1)$ by exact integration of the off-diagonal exponentials. Since $|\widehat\mu|\le1$, the integral defining $H$ is infinite. Compactness on that finite simplex and the slope argument now give a finite rate for every finite $\tau$; the tilt proof is unchanged with the minimum taken only over sampled times. On nested finite grids with dense union and $\tau\ge\tau_*$, these finite rates tend to infinity: approximate $\mu_*$ weakly by measures supported on the grids and use continuity for each fixed tilt, then take the supremum over tilts.

## Phase-independent obstruction strictly above the horizon

If $\tau>\tau_*$, choose a smooth probability density $\mu$ inside $[0,1]$ with $H(\mu)<\sqrt\tau$. This is possible by shrinking a minimizer affinely into the interior (which multiplies $H$ by the inverse square root of the shrinkage factor) and convolving with a sufficiently small smooth nonnegative mollifier (which can only decrease the integral).

For this single averaging window and almost every realization,
$$
 \int_0^1 Y_r(t)\,\mu(dt)
 \le r^{-4}\sum_{j\ge0} c x_j^{-3/4}
                     |\widehat\mu(\tau\sqrt{2\pi x_j})|,
 \qquad x_j=(j+1/2)/r^4 .
$$
The integrated series equals the sum by $L^2$ convergence, and is now absolutely convergent for all choices of phases by smooth Fourier decay. The same decay bounds the Riemann tails at infinity, and the near-zero tail is $O(\epsilon^{1/4})$. The bound therefore tends to $H(\mu)/\sqrt\tau<1$. The strict continuum event would force this average above one, so is impossible for sufficiently large $r$.

Finally take $r=\sqrt{\tau/T}$ in the positive-probability subcritical result and in the supercritical obstruction. Squeezing $\tau$ from both sides gives the asserted essential-supremum limit. The distinction is between a finite sensor array, whose nondecaying Fourier lines can recruit arbitrarily many modes, and an actual continuum interval, which permits a smooth averaging window that caps the total available amplitude.
