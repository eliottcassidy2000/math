# The restart law regularizes both sides of the size-biased peel at once

Let a drift-free positive Poisson jump field have an arbitrary Lévy measure nu and an almost surely positive finite total with strictly positive continuous density f on (0,infinity). Suppose a finite-valued nonincreasing nonconstant g gives a common additive size-biased peel law on a dense set of pinned totals. Use the canonical Palm kernel at the tested totals. Then g is necessarily smooth and strictly decreasing, nu has a positive continuous density, and the only possibilities are the gamma/log and half-stable/reciprocal clocks.

The two starting regularities cannot just be removed in succession by the previous averaging arguments: one assumed a density for the jumps and the other a differentiable clock. The bridge here is a Volterra identity identifying an exponential family of pinned totals.

## Move from dense totals to almost all totals

Write phi(dw)=w nu(dw). At a total t, the canonical law of the peeled mass w<t has density f(t-w)/(t f(t)) with respect to phi. It integrates to one for almost all t, by the Palm identity (the total has no atom at zero). At such a t, choose a sequence of tested totals tending to it. Off the at most countable set where w=t is a phi atom, the Palm densities converge pointwise; equality of their integrals gives L^1 convergence by Scheffe. Moreover g has only countably many discontinuities. For almost every t, both t and t-w avoid them for phi-almost all w, by Fubini. Thus the transformed common law holds for almost every t, with no input smoothness of g or nu.

There can be no flat interval of g. If a maximal flat interval starts at a>0, take good totals t decreasing to a inside it. The common zero atom is bounded by a constant times phi((0,t-a]), which tends to zero, yet it is positive inside the interval because there are jumps arbitrarily close to zero. An initial flat interval would instead force the common law to be identically zero. Fubini would then give g(t-w)=g(t) for almost every t>w for phi-almost every fixed positive w. Monotonicity makes such a function constant. Hence g is strictly decreasing and the common increment U is positive. Its upper support for small t also forces g(0+)=infinity.

## A Volterra identity forces continuity of the read

For q>0 let M(q)=E exp(-qU), c_q=1/M(q), and h_q(t)=f(t)exp(-qg(t)). The common law gives
\[
 t h_q(t)= c_q(\phi*h_q)(t)
\]
almost everywhere. Its Laplace transform is justified even without a growth bound on g: for s>0 put I_T=integral_0^T exp(-st)h_q(t)dt and P_s=integral exp(-sw)phi(dw)<infinity. Integrating the equation yields R(I_T-I_R)<=c_q P_s I_T for T>R. Choose R>c_q P_s to bound I_T uniformly. The resulting transformed differential equation and the Lévy exponent Psi give
\[
 \widehat h_q(s)=K_q\exp[-c_q\Psi(s)] .
\]
In particular h_q is a multiple of the total density at time c_q of the same subordinator. Because U>0, c_q continuously runs from 1 to infinity. Select q with c_q=2. Then h_q is a multiple of f*f, continuous and positive on (0,infinity): on compact t-intervals the convolution endpoints are uniformly controlled by integrability at zero and boundedness of the other factor away from zero. Dividing by f recovers exp(-qg) as a continuous function almost everywhere. A monotone read agreeing almost everywhere with a continuous function agrees everywhere. This proves continuity of g without assuming any jump density.

## Convexity and the exact power scale

The common increment law is non-atomic. If phi had an atom at w0, then on every compact interval of totals above w0 its Palm weight is bounded below. Therefore the continuous map t -> g(t-w0)-g(t), first on the full-measure set of good totals and then everywhere, would take values in a finite set of common atoms there. It would be locally constant, hence constant, contradicting g(0+)=infinity as t decreases to w0. With phi non-atomic the transformed common law is non-atomic as well.

Write H for its CDF. For any fixed 0<w<t, continuity in t of the short physical integral gives, now for all t,
\[
 H(g(t-w)-g(t))
   =\int_0^w \frac{f(t-z)}{t f(t)}\,\phi(dz).
\]
The identity extends from good totals by continuity of both sides; near a fixed pair (t,w), the truncated right side only sees t-z bounded away from zero. In particular, uniformly for each fixed t as w decreases to zero, it equals (1+o(1))*phi((0,w])/t.

For t1<t2 this implies g(t1-w)-g(t1)>g(t2-w)-g(t2) for all sufficiently small w, by comparing the two H values. At differentiability points this orders A=-g' nonincreasingly. It also bounds the upper left difference quotients at every t>t0 by A(t0) whenever t0 is a differentiability point. This proves local Lipschitz continuity: on a compact interval to the right of t0, the continuous function g(t)+(A(t0)+eta)t has strictly positive lower left derivative and so cannot decrease (a smaller later value would give a minimum contradicting the left derivative). Let eta decrease. Hence g is locally absolutely continuous, and its derivative order makes it convex. An interval of constant slope would contradict the strict small-increment comparison.

Use a continuity point t0 of the resulting monotone slope A. At every other nearby continuity point t, sandwich the dilation A(t)/A(t0) by the small increments at bracketing totals to get the ratio limit H(lambda u)/H(u)=t0/t. The multiplicative group of positive dilations admitting such a finite nonzero limit is dense: it contains nonidentity dilations accumulating at 1, by strict slope order and continuity at t0. Monotonicity makes its multiplicative ratio a power lambda^gamma on this dense group and then on every dilation by squeeze. The exponent gamma is positive since the ratios are nonconstant. For almost every t the short-increment relation now gives t A(t)^gamma constant. Local absolute continuity therefore identifies g with its smooth logarithmic or negative-power form everywhere, as in the earlier scale argument; divergence at zero forces gamma<=1.

## Recover the missing density and finish

With the smooth power/log clock in hand, use the [starting-total averaging argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797045900313909): for fixed physical jump w the map t -> g(t-w)-g(t) has strictly negative derivative. Averaging over a smooth density of totals produces a continuous increment density on every compact positive interval; on the relevant (t,w) the derivative is bounded away from zero and the physical jump measure is finite. Its density is positive by choosing the averaging window to cover the total taking a support jump w to the requested increment (the limit range for fixed w is all positive increments). Unpinning at a good total gives a positive continuous density of phi locally on (0,t), and arbitrary good totals cover (0,infinity). These now fall under the [continuous-density rigidity](https://app.slack.com/archives/C0CR5PHT4LR/p1797045761084829), which needs only the exact mixed derivative in distributions. Thus no differentiability input is needed for either read, and no absolute continuity input for the Lévy measure.
