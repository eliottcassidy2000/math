# A conditioned extreme live-prime height grows until one marked death

Let Z(t) be the compensated stationary harmonic process of the [live-prime Poisson model](https://github.com/eliottcassidy2000/math/commit/62e842bcda44e708f58407b66db0996626963f95), with c=1/b. Fix a finite U. Conditionally on Z(0)>L, as L tends to infinity the path Z(t)/L on [0,U] has the limit
\[
 t\ \longmapsto\ Y e^t\,\mathbf 1_{\{\xi>t\}},
\]
where Y is Pareto with Pr(Y>y)=1/y for y>=1 and xi is an independent rate-one exponential. This convergence holds in J1. Thus an extreme observed on the aggregate height is caused by one observable prime-scale jump: its normalized contribution swells deterministically until its lifetime ends, and then the scaled residual path disappears.

## Rare-event path bound

Write the initial Poisson weights as z=1/x; the marked process in (z,xi) has intensity c dz/z^2 times the Exp(1) lifetime law. For a>0 there is the decomposition
\[
 Z(t)=\sum_{z>a}e^tz\,\mathbf 1_{\{\xi>t\}}+
       M_t^{(a)}+c(\log a+t),
\]
where M_t^(a) is the compensated contribution from weights at most a. The time-dependent indicator multiplied by e^t is a martingale for each fixed particle. Finite lower truncations, then L^2 convergence, show that M_t^(a) is a square-integrable martingale under the joint filtration revealing all initial locations and deaths to date. Direct computation gives E|M_U^(a)|^2=c e^U a. Consequently
\[
 \Pr\left(\sup_{t\le U}|M_t^{(\epsilon L)}|>\eta L\right)
      \le 4ce^U\epsilon/(\eta^2 L).
\]
The number of weights above epsilon L is Poisson with mean c/(epsilon L); two or more cost O_epsilon(L^-2).

Fix eta>0 and choose epsilon small. Off the two exceptional events above, after dividing by L the entire path differs by at most eta+o(1) from the path of at most one large particle. At time zero, the events Z(0)>L and {there is an initial weight above L} can differ there only if the unique large particle is in a window of width O(eta L) around L, whose probability is O(eta/L). Divide all error bounds by c/L, then let epsilon tend to zero and eta tend to zero. This simultaneously proves Pr(Z(0)>L)~c/L and gives the rare-event path approximation in conditional probability. The unique particle above L has scaled Pareto size and an independent lifetime asymptotically, by the Poisson intensity, proving the asserted path limit.

## Exact forecast from the extreme limit

For a>=1 the conditional limiting probability of reaching level a before time U is
\[
 \Pr\bigl(Y e^{\min(\xi,U)}>a\bigr)
     =\frac{1+\min(U,\log a)}{a}.
\]
The supremum is understood just before death if death precedes U. For an equal-level check at time u the limit is instead e^-u: reaching a large value later, and still carrying it at a specified cutoff, are distinct observations. Taking U to infinity *after* the extreme scaling gives the one-episode maximum tail (1+log a)/a, not a claim about the supremum of the original stationary process over all time.

This is a conditional path theorem for the limiting random-bank mass. It does not assert that the rare-event asymptotic commutes with taking the integer cutoff to infinity at a growing L.
