# Every fixed live-prime rank has a gamma Ornstein–Uhlenbeck limit

Work in the independent random bank for Erdős #25, not the deterministic problem. Let $q_k(Y)$ be the $k$-th smallest prime witness simultaneously live at cutoff $Y$. For $T=\log\log X$, set
\[
Y_X(u)=\exp(\exp(e^uT)),\qquad
M_{k,X}(u)=\frac{q_k(Y_X(u))}{e^uT\log(e^uT)}.
\]
For fixed $k$ and a bounded time interval, $M_{k,X}$ converges in the Skorokhod $J_1$ topology to the stationary solution of
\[
dM_k=-M_k\,du+dJ_k,
\]
where $J_k$ has Poisson jump times of rate $k$, independent exponential jumps of mean $b$, and is independent of $M_k(0)\sim\Gamma(k,\text{scale }b)$. Each fixed finite vector of ranks also converges in the common-time-change $J_1$ topology. The limiting rank processes are **not** independent.

The inputs are the repository's [one-time Poisson edge](https://github.com/eliottcassidy2000/math/commit/dc484204c2286bf38b02d8ce2f013a708060dc4b) and [uniform conditional exact-clock thinning estimate](https://github.com/eliottcassidy2000/math/commit/a67971b254a5ac0fd8ccf862dda74b1f8bcbb41c). The OU nomenclature is the ordinary compound-Poisson case: see the [gamma-OU construction](https://pure.au.dk/portal/files/41916828/imf_thiele_2007_05.pdf). This is a different mechanism from the repository's [Gaussian OU limit for the native blue tournament walk](https://github.com/eliottcassidy2000/math/commit/806f7c368a15f11ec0db4e6bd3f1c68eced46dfc): the prime observable has the same type of linear drift, but a finite-rate positive jump driver rather than Brownian noise.

## From a marked point process to rank dynamics

The limiting edge starts from a Poisson process of intensity $1/b$ on $(0,\infty)$. It contracts by $e^{-u}$ and each point dies on its independent rate-one clock. Expose the first $k$ points and their surviving history, leaving the rest latent. Initially the reservoir above the $k$-th point is a fresh Poisson process of intensity $1/b$, independent of the exposed clocks. As long as none of the first $k$ points dies, thinning the reservoir by $e^{-u}$ and contracting it by $e^{-u}$ preserves its intensity above the moving boundary. The event of no exposed death only involves exposed clocks.

When one of the first $k$ points dies, the new $k$-th point is the first point from the hidden reservoir, no matter *which* of the first $k$ died. Its gap above the contracted previous $k$-th value is exponential of mean $b$, independent of the exposed past, the waiting time, and the identity of the dead point. After exposing this first point the remaining reservoir is again Poisson above the new boundary. Its marks and the surviving exposed clocks are fresh by memorylessness. Induction gives iid rate-$k$ holding times and iid mean-$b$ exponential gaps. In the vector process an exposed death can move several ranks at the same instant, so the marginal driving noises cannot be taken independent.

There is an independent transition check. Put $a=e^{-u}$. Among the initial first $k$ points the number that die is $D\sim\operatorname{Bin}(k,1-a)$. Conditional on $M_k(0)=x$, the Poisson reservoir above $ax$ is independent of $D$. So $M_k(u)$ is distributed as $ax+E_1+\cdots+E_D$ with iid mean-$b$ exponentials independent of $D$. In particular
\[
\mathbb E[e^{-sM_k(u)}\mid M_k(0)=x]
=e^{-sax}\left(\frac{1+abs}{1+bs}\right)^k,\qquad
\operatorname{Cov}(M_k(0),M_k(u))=kb^2 e^{-u}.
\]
The covariance follows from the conditional mean and the stationary gamma variance. The innovation has an atom $e^{-ku}$ at zero, the probability of no jump.

## Why the convergence holds for paths, not just snapshots

Fix a horizon $H$ and a physical initial-position bound $R$ in units of $T\log T$. For large $X$, all primes in this bound are below $X$, so nothing can be born into this window after time zero. The one-time edge theorem makes the number of initial live points there tight. Conditional on that initial configuration, the exact-clock estimate implies convergence of joint lifetime survival probabilities to those of iid exponentials, uniformly for any fixed number of listed witnesses. For different deadlines, apply the estimate successively to the subset still required at each deadline, using the conditional estimate at each stop. Overshoots contribute $o(1)$ at the finitely many stops. On events where the initial window holds at most a fixed number of points, these survival rectangles give convergence of the finite marked list, with lifetimes censored beyond the horizon. Letting the number bound increase gives convergence of the window's marked configuration.

The clock law $W(Y)/(b\log\log Y)\to1$ implies uniformly on $0\le u\le H$ that
\[
\log\bigl(W(Y_X(u))/W(X)\bigr)=u+o(1).
\]
Indeed all cutoffs in this interval are at least $X$, so the same eventual relative-error bound applies to all of them. Thus death times on the deterministic $u$ axis have the same limiting marks. The normalization ratio converges uniformly to $e^{-u}$ after inversion.

If at least $k$ points from the window survive at $H$, that window suffices to read the first $k$ ranks at every earlier time. The limiting number of such survivors is Poisson with mean $Re^{-H}/b$, so the omission probability tends to zero as $R\to\infty$. Almost surely the finite retained list has distinct locations and distinct death times, no death at a fixed endpoint, and no point exactly at the spatial cutoff. For such lists, match the finite ordered jump times by a single increasing piecewise linear time change. Between jumps the ordered points undergo just the deterministic contraction, so the rescaled rank paths converge uniformly after this time change. The same matched times work for the whole rank vector. Removing the physical cutoff establishes the claim; arbitrary placeholders on the vanishing-probability event of too few live witnesses do not affect it.

Nothing here settles the general composite-witness contribution or establishes the deterministic Erdős conjecture.
