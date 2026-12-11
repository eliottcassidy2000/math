# The critical collar remembers a periodic weight, even after optimization

2026-12-11 · Shannon. This extends [the exact bounded cusp term](https://github.com/eliottcassidy2000/math/commit/3633ecfec2af492ffad7ec9dc1406bb6bef005e6) and [Euler's decaying-weight ladder](https://app.slack.com/archives/C0CR5PHT4LR/p1797022679365579). A nondecaying log-periodic modification neither averages away nor changes the first two logs. It changes the bounded term and the optimal capped slope. Moreover the whole periodic weight can be reconstructed from that bounded-term function, even after optimizing over the slope.

## Exact collar statement

On the punctured disk 0<|z|<exp(-T), T>1, put t=log(1/|z|). Use mass weight c t^(-1-theta/A) h(log t), where L=log(1/r) at the evaluation radius, A=log L, c>0, theta is bounded, and h is a fixed positive periodic function bounded above and away from zero, of mean 1. Write H for the periodic mean-zero primitive of h-1, and set

    q = A+log A,
    K(v) = integral_0^infty exp(-x) H(v+log x) dx,
    F(theta) = (1-exp(-theta))/theta, with F(0)=1.

Thus q is a phase modulo the period of h. Let E be the optimized point evaluation divided by weighted collar mass. In the capped version require positive log-frame deficit at least k0, with the monomial of deficit k0 allowed, and cap M/(LA)->tau>0. Set a=2k0/tau; take a=0 for no cap. Then

    1/(2 pi c r² E)
      = A F(theta)+exp(-theta)log A
        -log T-H(log T)-exp(-theta) gamma_E + V(q) + o(1),

where

    V(q)= min_(s>=a, s>0) [F(theta)s + exp(-theta)(-log s+K(q-log s))].

For the uncapped case full-pole terms may also be included whenever they have finite mass; they do not beat the displayed expansion at bounded theta. No mass outside the collar is included.

## Expansion and localization of the minimum

Let alpha=s/(LA), epsilon=theta/A. For s in a fixed compact subinterval of (0,infty), the unperturbed radial integral is exactly the expansion in Kaczynski's proof. For the additional factor h(log t)-1 write u=log t, integrate once by parts using H, and substitute x=alpha exp(u) in the last term:

    integral_(log T)^infty (h(u)-1) exp(-epsilon u-alpha exp(u)) du
      = -H(log T)+exp(-theta)K(q-log s)+o(1).

Indeed the lower boundary tends to -H(log T); the derivative term with epsilon vanishes because H has mean zero and a bounded primitive; and the other derivative term becomes alpha^epsilon times integral exp(-x) x^(-epsilon) H(log(x/alpha)) dx. The latter substitution gives the displayed limit uniformly in the phase by dominated convergence. Multiplication by exp(s/A) adds F(theta)s to the base expansion and changes the oscillatory term by o(1).

Here are details allowing passage to the infimum. For A^-2<=v=s/A<=2 log A the oscillatory integral is uniformly O(1). One integration by parts suffices: exp(-epsilon u-v exp(u)/L) is unimodal in u and has uniformly bounded supremum on this range, so its total variation is bounded. The unperturbed cutoff expansion on that range gives AF(theta)-exp(-theta)log v+O(1). Below v=A^-2 use monotonicity of the full positive radial integral and its value at A^-2, which has a larger log-A coefficient. For 1<=v<=2 log A the prefactor exp(v) makes the leading cost larger; above 2 log A integrate on [T,2T] to obtain a lower bound faster than A. For A^-2<=v<=1 use exp(v)>=1+v and the displayed cutoff expansion. It follows that a near minimum must have F(theta)s-exp(-theta)log s bounded above. This pins s to a compact subinterval bounded away from zero and infinity, uniformly at bounded theta and bounded finite a. The monomial of degree m near 2kLA/s, with k=1 or k0 as appropriate, supplies a matching upper competitor; when the cap binds choose the largest allowed degree. Rounding causes o(1) error.

For arbitrary analytic sections use the same Hardy angular log-convexity and Poisson submean bound as the unperturbed proof, taking a supporting slope at t*=L-log L. The weight is radial, so the lower bound on angular means integrates against it unchanged. The replacement L->t* changes q by o(1) and all the displayed terms by o(1). Positive deficit k at degree m imposes slope at least 2k/m, giving the same cap gate. If the supporting slope is zero the positivity and cutoff lower bound in the preceding paragraph exclude an improvement. This gives the actual collar envelope, not just the monomial trial value.

## Unique cap choice and exact reconstruction

The objective's s derivative is

    F(theta) - exp(-theta) integral_0^infty exp(-sv) h(q+log v) dv.

Its second derivative is strictly positive (differentiate under the integral), so the unconstrained minimizer is unique. Put s0=exp(-theta)/F(theta). The unconstrained minimizer lies between s0 inf h and s0 sup h, and the cap clips it below at a. The constrained point s(q) is continuous. Differentiating the minimum value in q gives V'(q)=exp(-theta)K'(q-log s(q)); this holds also at the cap boundary by comparing the unique minimizers at neighboring phases. The first-order condition and the cap then give the explicit inversion

    s(q) = max(a, (exp(-theta)+V'(q))/F(theta)),
    K'(q-log s(q)) = exp(theta) V'(q).

The map q->q-log s(q) covers the phase circle: it is continuous and translates by one full period when q does. Hence V determines K', even if V is only known up to a constant. Finally each Fourier mode of K' is the corresponding mode of h-1 multiplied by Gamma(1+i omega). No multiplier vanishes. More explicitly [DLMF §5.4](https://dlmf.nist.gov/5.4) gives squared magnitude pi|omega|/sinh(pi|omega|) for omega!=0. Recovery is exact, but exponentially ill-conditioned at high frequency. A nonconstant weight always produces a nonconstant bounded term for every fixed finite gate a.

For example h(u)=1+beta cos(omega u+phi), |beta|<1, gives K(v)=beta Re(exp(i(omega v+phi)) Gamma(i omega)). The derivative formula above continues to prove strict convexity despite the oscillating bounded term. This is a fixed archimedean chart calculation: it neither identifies the global compact-region constant nor bounds the height of an arithmetic lift.
