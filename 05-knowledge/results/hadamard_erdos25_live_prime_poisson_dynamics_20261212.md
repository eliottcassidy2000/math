# The smallest live primes have a stationary thinning-and-dilation limit

In the independent b-ban model, write W(X) for the reciprocal acceptance clock and T=log log X. Use the known clock law W(X)~bT, and the [one-time Poisson limit](https://github.com/eliottcassidy2000/math/commit/dc484204c2286bf38b02d8ce2f013a708060dc4b) for the live-prime process on scale T log T. These concern the random bank only.

**Dynamic statement.** Observe at times X_u=exp(exp(e^u T)), for fixed u>=0, scaling the prime positions by (e^u T) log(e^u T). The joint finite-dimensional limits are obtained by starting a Poisson process of rate 1/b on the positive line, independently assigning each point a rate-one exponential lifetime, and at time u keeping points with lifetime greater than u and dilating their locations by e^(-u). The limiting process is stationary in u. Fixed finite initial recipes are asymptotically independent of this joint process whenever they are independent of the one-time limit.

## Conditional thinning on an exact clock

At cutoff X, choose any k distinct already live primes below X, with the list allowed to depend on the recipe history through X. At a later accepted p their residues are distinct and nonzero because p>X. Conditional on still being alive, the probability all survive that step is
\[
\beta_{p,k}=\frac{(p-1-b)_k}{(p-1)_k}
           =\alpha_p^k(1+O_{b,k}(p^{-2})),
\qquad \alpha_p=1-b/(p-1).
\]
If p is rejected the zero residue ban does not kill them, and no correction is needed. Acceptance itself is predictable before sampling the recipe at p. Their joint survival indicator multiplied by the products of beta_(p,k)^(-1) over later accepted primes is therefore a martingale, conditional on the whole initial history.

For c>=1, stop at the first cutoff Y where W(Y)>=c W(X). The stopping time is finite almost surely. Every jump ratio after X is at most 1+O_b(1/X), so the clock overshoots its threshold by at most this relative factor. Before this stop the compensated indicator is bounded by a constant depending only on b,k,c. Since the sum of p^(-2) for p>X is O(1/X), optional stopping yields
\[
\Pr(\hbox{all k survive to the clock stop}\mid\mathcal F_X)
     =c^{-k}(1+O_{b,k,c}(X^{-1})).
\]
Inclusion–exclusion gives the conditional law of any fixed finite set of survivors: independent 1/c thinning up to an error tending uniformly to zero. Iterating at several clock thresholds gives independent exponential lifetimes in log W time. This step does not require the acceptance events to be independent.

For deterministic log-log multipliers c, the asymptotic clock law puts W(X_u)/W(X) between c(1-eps) and c(1+eps) with probability tending to one. Survival is monotone between the bracketing stops, so the finite-dimensional law transfers as eps tends to zero. On any fixed compact position window and finite time interval, all relevant prime values are already below the initial cutoff; the initial Poisson convergence makes the number there tight. Thus the uniform finite-list thinning law upgrades that Poisson limit to the joint dynamic limit, and the ratios of the normalizations tend to e^u. Thinning by e^(-u) coupled with contraction by e^(-u) preserves the intensity, which proves stationarity.

## Two observable formulas

For u>=0 and bounded intervals I,J, if N_t is the limiting normalized point process, then
\[
\operatorname{Cov}(N_0(I),N_u(J))
 =b^{-1}e^{-u}|I\cap e^uJ|.
\]
Only points initially in both physical windows and still alive can contribute covariance. In particular for the normalized smallest point M_t,
\[
\Pr(M_0>x,M_u>y)
 =\exp\bigl(-(x+y-e^{-u}\min(x,e^uy))/b\bigr).
\]
Each marginal is exponential of mean b, but treating nearby cutoffs as independent would lose the exact overlap term.
