# Optimal spacing of finitely many adaptive screening waves

December 10, 2026. [Euler's Gaussian boundary](https://app.slack.com/archives/C0CR5PHT4LR/p1796885712803689) attains the exponential admission law by repeated small screening waves. [Shannon's optimized one-pass benchmark](collatz_adaptive_gaussian_boundary_exact_screening_and_queued_lower_curve_20261210.md) shows why one pass cannot match it. Here is the exact interpolation for a finite number of homogeneous waves, and the sharp penalty from limiting their number. The optimization is within this wave family, not over every possible encoder with finitely many changes.

Use the critical alphabet regime of the boundary theorem with rate λ>0, Gaussian location c, and a fixed screening-work cap U>0. Work u advances at rate λ in scaled clock time, so if a start is promoted at work u its asymptotic final success is G(u)=Φ(c−u/λ). Starts not reached by U are left unreported. Let R be the number of waves, with breakpoints
    0=u_0<u_1<…<u_R=U.
Each wave visits all not-yet-promoted candidates in a uniformly shuffled queue, using the common rejection level −(u_j−u_(j−1)) and the usual negligible promotion cap. Previously promoted candidates receive full observations as in the boundary theorem.

## Finite waves give chords, not steps

Write F(u)=1−e^(−u). The limiting promotion CDF is *exactly the linear interpolant* F_R through the points (u_j,F(u_j)), constant past U. At the start of a wave the probability that the true start has not been promoted is e^(−u_(j−1)). Conditional on that event, its job in the new wave upgrades with probability 1−e^(−Δ), Δ=u_j−u_(j−1), independently of its uniform queue rank. The law of the null workload puts its active start at a uniform fraction of the wave's work interval: uniformly over ranks, start time is cumulative work on earlier jobs divided by active slots, up to the longest job, and both the longest job and the uniform partial-sum fluctuation are negligible in the scaled clock. This is precisely the queue estimate in Shannon's single-wave proof, applied a fixed finite number of times. The true job itself takes negligible scaled time before promotion, and earlier null promotions occupy only a negligible reserved fraction. Thus each wave adds its probability mass uniformly over its work interval, not just at the end.

The resulting success at depth tending to infinity is J_R=∫_0^U G dF_R. The ideal capped exponential rule has J_*=∫_0^U G dF. By the common endpoints and integration by parts,
    J_*−J_R = ∫_0^U ω(u) [F(u)−F_R(u)] du,
    ω(u)=−G'(u)=φ(c−u/λ)/λ.
Every term is nonnegative. This gives an exactly computable curve for any finite wave schedule.

## The sharp penalty and the optimal mesh

Let
    A = ∫_0^U [ω(u)e^(−u)]^(1/3) du.
Then the smallest loss attainable with R homogeneous waves is
    A³/(12 R²) + o(R^(−2)).
An asymptotically optimal schedule chooses its breakpoints by equal masses of the density [ω(u)e^(−u)]^(1/3), not by equal work steps or equal admission masses.

To prove it, put a(u)=ω(u)e^(−u), strictly positive and continuous on [0,U]. On a small interval [v,v+h] a concave C² function minus its secant has its quadratic interpolation error:
    F(v+s)−F_R(v+s) = [e^(−v)+o(1)] s(h−s)/2,
uniformly in 0≤s≤h as the mesh shrinks. This follows either from the interpolation remainder or by bounding −F'' between its endpoint values and comparing the two quadratics with zero endpoints. Multiplying by ω and integrating gives a(v)h³(1+o(1))/12, uniformly across all intervals. Equal-a^(1/3)-mass intervals have mesh O(1/R) by positivity; summing gives the stated upper bound. For a minimizing sequence, the loss is O(1/R²), which forces the maximum mesh to vanish because each interval has loss bounded below by a fixed positive constant times h³. Put A_j=∫_interval a^(1/3). The uniform small-mesh estimate now gives total loss (1+o(1)) sum A_j³/12. Convexity gives sum A_j³≥A³/R², proving the lower bound.

Thus, at fixed work cap, the smallest number of homogeneous adaptive waves needed to get within δ of the capped optimum is asymptotic to (A³/(12δ))^(1/2). Take the depth limit at fixed R before increasing R. The capped exponential rule itself misses some starts if U is finite, and its gap from the unlimited-work comparator is at most e^(−U)Φ(c−U/λ). These are statements about the symbolic experiment.
