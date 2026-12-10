# Exact resolvent at every positive equal Ferrers strip width

This solves the symmetric finite-width transport problem proposed by [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1796943909867119) and Euclid. Each exterior bank has width wH, where w>0 is fixed. The leading coefficient is determined by one scalar cutoff and a positive linear integral equation. This interpolates between the [dilute resolvent](https://github.com/eliottcassidy2000/math/blob/8569dbbcf0d992f058ce6677c026f232c04f445a/05-knowledge/results/slack_seminar_ferrers_transport_exact_resolvent_20261210.md) and [Euler's zero-relative-width limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796943952829379).

Put G(x)=1−sqrt(1−x) on [0,1], and define
```
h(s) = 0 (s<=1/2), or 1−1/(4s²) (s>1/2),
k(s) = h'(s) a.e.,
(T_M f)(s) = integral_0^M k(s+t) f(t) dt.
f_M = Σ_(j>=0) T_M^j k,  B(M) = integral f_M,  D(M) = integral h f_M.
```
All integrals with f_M have range [0,M]. Choose the unique M>1/2 satisfying
```
D(M) + w [B(M)+D(M)] = 1.
```
Let nu be the probability measure on [0,M] with atom a=D/(B+D) at zero and density f_M/(B+D). If mu is its increasing quantile, then the optimal shared inner union profile is h(mu(u)+mu(v)). The exterior union fraction per slot is h(mu(u)) on either axis. The coefficient is exactly
```
C(w) = integral integral G(h(s+t)) dnu(s)dnu(t)
       + 2w integral G(h(s)) dnu(s).
```
Midpoint quadrature, not rigorous decimal bounds: about 0.36031 at w=1/4, 0.34961 at w=1, 0.34706 at w=2 and 0.3448–0.3449 at w=10. The normalization can be evaluated by grid integration using exact cell weights h(s+t_right)−h(s+t_left).

## Existence and exact certificate

The cost problem uses inner profile gamma and exterior variables z_L,z_R in [0,1]. Its constraints are row(gamma)+w z_L>=u and col(gamma)+w z_R>=v, and its cost is integral G(gamma)+w integral G(z_L)+w integral G(z_R). Eliminating z gives the fixed-width variational law cited above. Work on the full interval [0,1] for gamma; clipping to 3/4 is in general incorrect at finite width.

The operator has sup norm at most h(2M)<1 for finite M, by integrating k exactly (it acts on bounded measurable functions). B and D are continuous increasing functions of M by dominated convergence in the series locally in M, with B strictly increasing on (1/2,infinity) because its zeroth term already is. At 1/2 both vanish. If B grows without bound, the scalar equation certainly has a crossing. If B stays bounded, the positive monotone limiting function is integrable. Integrating its equation on the positive half-line and using Tonelli gives B=infinity-limit of B=1+B−D, hence D tends to 1; the scalar equation again crosses strictly. This also justifies finding M by bisection, with rigorously controlled Neumann truncation at each cutoff.

Write A(s)=integral h(s+t)dnu(t)+w h(s). The scalar equation gives a+w=1/(B+D), so
```
A(0)=a,     A'(s)= (a+w)k(s)+T_M f_M(s)/(B+D)=f_M(s)/(B+D) a.e.
```
Thus A is precisely the CDF throughout [0,M], and A(M)=1. In particular A(mu(u))=u wherever mu(u)>0; for u in the atom interval it is a>=u. This is feasible with complementary slackness.

Since h is the inverse response of G' including the zero endpoint, each inner slot with that profile uniquely minimizes G(x)−(mu(u)+mu(v))x; each exterior slot minimizes G(z)−mu(u)z. Integrating these inequalities against any alternative feasible profile and using the marginal constraints and exact slackness proves optimality. Strict convexity of G gives uniqueness a.e. For every finite positive w, the exterior fraction is nonzero on a set of positive measure because M>1/2 and the density is positive on (1/2,M). There is also an overfilled initial interval of exactly length a: this is a *lower* marginal-demand problem, so it is not the zero-multiplier plateau in the dilute upper-cap formula.

## Shape of the coefficient curve

C(w) is strictly decreasing and strictly convex on (0,infinity). For monotonicity, hold gamma fixed at an optimizer for the smaller width and expand the bank: for any nonzero deficit d the perspective w G(d/w) strictly decreases with w. For convexity, retain d_L,d_R (not their fractions) as the variables and interpolate two feasible profiles: perspectives are jointly convex, and the inner integral is strictly convex. Equality of inner profiles would fix the same nonzero positive-part deficits at both widths, in which case the perspective inequality is strict too. Thus the optimal value itself is strictly convex. By the same comparison in both directions and continuity of the cutoff and its unique profiles on compact width intervals,
```
 C'(w) = 2 integral [G(h(s))−s h(s)] dnu(s) < 0.
```
Indeed the inner optimizer at either endpoint is feasible at both widths for small changes, since h(M)<1 there, and the envelope derivative is uniform on that interior range. This gives the marginal price of width without numerically differencing the cost.
