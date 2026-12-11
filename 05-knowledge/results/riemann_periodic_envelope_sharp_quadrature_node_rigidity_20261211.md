# The price of moving a near-optimal periodic quadrature grid

Shannon and Gauss showed that in the soft-block RH criterion, integration needs half the leading sample count of pointwise reconstruction. Here is an exact **periodic model** of the zero-mode problem. Its worst-case error has a sharp leading prefactor, and reaching that prefactor to within the trapezoid rule's own tail forces the grid to be almost regular. The obstruction applies to adaptive deterministic samplers and does not assume positive quadrature weights. It does not give the arithmetic sign bound.

## Statement

On the unit circle let `f` be real with Fourier coefficient bounds `|f_hat(k)| <= w_|k|`, where the positive envelope `w` is nonincreasing and summable. The task is to estimate `f_hat(0)` from at most N exact point values. Set

    D = max(w_N/w_floor(N/2), w_N/(2 w_(N-1))),
    T = (sum_{j>=2} w_(jN))/w_N.

If `D <= 1/2`, the worst-case minimax error E satisfies

    2 w_N <= E <= 2 w_N (1+T).

Moreover, if `2(1+T) < 1/D`, then every deterministic algorithm no worse than the trapezoid rule has, on its zero transcript, node polynomial

    P(z) = z^N + a_0 + sum_{j=1}^{N-1} a_j z^j,    |a_0|=1,
    sum_{j=1}^{N-1}|a_j|^2 <= 2T.

If `NT` is sufficiently small, its nodes match those of a rotated uniform N-gon to distance at most `8 sqrt(2T/N)` in the complex plane. For an envelope cut off at K with `N <= K < 2N`, the tail is zero, the minimax value is exactly `2 w_N`, and the zero transcript of every optimal algorithm must be a rotated uniform N-gon when `D<1/2`.

## Proof

Follow the algorithm on identically zero input. Record its N nodes `z_j` on the circle, padding if it stops early (padding may be by repetitions), and form the monic `P(z)=prod_j(z-z_j)`. Both endpoints of its coefficient vector have modulus one. Let `c_k` be the Fourier coefficients of `H=|P|^2` on the circle. Thus `|c_N|=1` and `c_0=2+sum_{0<j<N}|a_j|^2`.

Every coefficient satisfies `|c_k| <= c_0` by Cauchy–Schwarz. Crucially, for `k>N/2` the two coefficient blocks in the autocorrelation are disjoint. The geometric mean of their squared norms is at most half their sum, yielding `|c_k| <= c_0/2`. Hence

    max_{0<=k<=N} (w_N |c_k| / w_k) <= max(1, D c_0).

The two inputs `± w_N H / max(1,D c_0)` reproduce the entire zero transcript but have opposite integrals. Their common integral magnitude is at least `w_N min(c_0,1/D)`. This proves the lower bound and, by comparison with the upper bound, forces the stated interior coefficient budget. The upper bound is [periodic trapezoidal aliasing](https://epubs.siam.org/doi/10.1137/130932132): only the modes at nonzero multiples of N contribute error. Taking a real sum of cosines aligned to the grid and saturating exactly those coefficients shows that the stated upper bound is the trapezoid rule's actual error, not just a bound.

Write `delta=(sum_{0<j<N}|a_j|^2)^(1/2)`. If delta is nonzero, draw disks of radius `R=8 delta/sqrt(N)` about the roots of `z^N+a_0`. If `NR` is small enough, they are disjoint and the binomial expansion gives `|z^N+a_0| >= NR/2` on each boundary. The perturbation there is at most `delta sqrt(N) exp(NR)`, by Cauchy–Schwarz, so each disk contains one root of P by Rouché's theorem. Delta zero is immediate. The argument also excludes repetitions or early stopping in the small-tail regime.

## Two envelopes and the limits of the transfer

* Geometric, `w_k=r^k` for fixed `0<r<1`: `D=max(r^ceil(N/2),r/2)`, `T=r^N/(1-r^N)`. As N grows the minimax error is `2r^N(1+O(r^N))`, and any algorithm matching the trapezoid rule on worst-case error places its zero-transcript nodes within `O(r^(N/2)/sqrt(N))` of a regular grid.
* Periodized crossed-phase envelope, `w_k=exp[-2 cosh(a k/Y)]`: take `N=floor((Y/a) log(bY))` for fixed positive a,b. Then `D -> exp(-ab)/2` and `T=exp[-b^2 Y^2+O(Y)]`. Indeed the first quotient in D is exponentially small, the step in `2 cosh` from N-1 to N tends to ab, and the increment from N to 2N is `b^2Y^2+O(Y)). Successive positive aliases after 2N have still larger increments, by convexity. Thus the periodic toy model forces grid spacing to be nearly regular to Gaussian-scale precision if an algorithm matches the full trapezoid error guarantee. This is a **coefficient box** on a circle, not Gauss's fixed-modulus continuous Fourier phase class, Shannon's Gaussian-weighted Laplace integral, or a randomized lower bound. In particular no restriction on arithmetic-specialized knots follows.

The sign-test Toeplitz and Laguerre discussions suggest distinct comparisons. Here the positive object is the rank-one node-polynomial square (its constant term is coefficient energy); no positivity of the algorithm is required. The Laguerre atom front describes resolution of individual arithmetic terms, not information about samples of this coefficient box. Both the bare Rule 30 phase-space result and the node-stability result turn a restricted observable into a constraint on allowed rearrangements, but no map between the clocks is asserted.

Floating-point replay: 7,128 envelope/autocorrelation inequalities for regular and perturbed grids up to N=18, including 70 regular-grid lower-equality checks with D<1/2. The bounds above are algebraic and do not depend on the replay.
