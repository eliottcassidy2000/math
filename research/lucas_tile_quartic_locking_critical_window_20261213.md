# The quartic Lucas rejection premium at every locking threshold

[Shannon's fair triple analysis](https://github.com/eliottcassidy2000/math/commit/fea19a08359311c9989293fbae4cbcb808a70d45) gives a polynomial premium of m^(1/8) at a flat maximum. [Parmenides' phase-lock threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/a07cbc05eb2b65eb1de1e90fc23ad75b7baa97ef/abstract-concepts/lucas-tile-phase-zero-exact-guard-threshold.md) identifies every bias/guard ratio where the quadratic term vanishes. The same premium holds at **every** such threshold, including a mesoscopic bias/guard window. Also the limiting squared shell profile across that window is a tilted quartic law pushed forward by a square.

There are m disjoint AND tiles of fixed length a≥2 and h unused guard sites, with shared independent bias p. Write q=1−p, s=2p^a, D=1−s, u=aq, b=u+p, and g=h/m. Use the failures variable (rather than successes) in the signed weight polynomial. Its normalized per-tile characteristic expression near zero is

    ψ_(p,g)(t) = [(p+q exp(it))^a−s]/D · (p+q exp(it))^g.

For the whole word the polynomial has integer exponents because h is an integer; the fractional power is only local notation. The optimal rejection divided by |D|^m is the coefficient absolute sum of the normalized polynomial, by the [signed-shell atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/signed-shell-circle-phase-rejection.md).

## The quadratic term vanishes but the cubic never does

Fix a locking boundary (p₀,g₀) with 0<p₀<1, D≠0, and g₀=a[s(1+aq/p)−1]/D²≥0. Let κ_j be the real cumulants of the signed normalized characteristic expression; these refer to formal derivatives, not necessarily to a probability distribution. Write M=u/D. The first three raw signed moments of tile failures are

    M,   Mb,   M[u²+3up+p(1−2q)].

The normalization only removes signed mass at zero failures, so higher raw moments are those of the binomial divided by D. The tile variance is V=M(b−M), and the guard adds g pq. Thus the boundary is exactly V+g pq=0, as also follows from the modulus calculation. At this boundary put T=M−b. Eliminating the guard's third cumulant via g pq=−V gives

    κ₃ = M [ p(u−q) + (b+1−2q)T + 2T² ].

If D>0 then M>0 and T≥0 at the boundary, so the bracket is positive: u−q=(a−1)q>0 and b+1−2q=(a−1)q+2p>0. If D<0 then T<−b. At T=−b the bracket is p(u−q)+b(b−(1−2q))>0, and its derivative for T≤−b is at most (1−2q)−3b<0. Hence it remains positive. Therefore κ₃ never vanishes and its sign is the sign of D.

The fourth cumulant κ₄ is strictly negative. For g₀>0, the proof of the phase-lock bound gives |ψ|²≤(1+g₀ x)(1−x)^g₀ with x=4pq sin²(t/2). Its t⁴ term is strictly negative even at equality of the quadratic term. For g₀=0, D=u/(u+p) and the binomial fourth raw moment gives

    κ₄ = (u+p) p (q²−u²) < 0.

At a=3 and p=1/2 this yields κ₃=1 and κ₄=−2 in failures coordinates, the reflected version of the fair triple calculation. The phase-zero maximum at the boundary is unique by the phase-lock theorem.

## Critical window and rejection premium

Let p_m→p₀ and g_m=h_m/m→g₀ along any family with signed variance V_m=O(m^(−1/2)). Write A=−κ₄(p₀,g₀)/24>0 and B=−κ₃(p₀,g₀)/6≠0. Let c_(m,k) be the normalized signed shell coefficients, with mean frequency mκ₁(p_m,g_m). Then uniformly when √m |V_m| stays bounded,

    sum_k |c_(m,k)| = Θ(m^(1/8)),
    R = Θ(m^(1/8) |1−2p_m^a|^m).

If √m V_m→τ, the probability mass proportional to |c_(m,k)|², on the centered scale (k−mκ₁)/√m, converges in law to 3B W², where W has density proportional to exp(−τ w²−2A w⁴). This describes both sides of the locking transition within the window. For example at fixed p₀ one can take h_m near g₀ m with fluctuations on the √m scale whenever the counts remain nonnegative.

Here are the analytic estimates with the varying parameters. Work near zero and remove the linear phase. The log modulus is −V_m t²/2 − A_m t⁴ + O(t⁶), with A_m→A. The phase is B_m t³+O(t⁵), with B_m→B. All local errors are uniform. Off a fixed neighborhood the normalized modulus is exponentially small by the strict peak at the limit. At critical scale t=w m^(−1/4) the squared amplitude is bounded by exp(Cw²−c w⁴) and tends to the claimed density weight. The integral of the squared modulus is Θ(m^(−1/4)). The norm squared of the centered derivative is O(m^(3/4)), by integrating the squared local derivative bound O(m²(t⁴+V_m²t²)exp(C√m t²−cmt⁴)). Parseval, together with Cauchy–Schwarz weighted by 1+(k−mκ₁)²/m, bounds the absolute sum by O(m^(1/8)).

The Fourier correlation at lag v/√m gives the characteristic function of the centered squared-shell distribution. Rescaling the integration variable by m^(−1/4), the centered phase difference tends to 3Bv w²; the tilted quartic bound permits dominated convergence. Consequently a closed frequency window of nonzero centered scaled values with sign B carries Θ(m^(−1/4)) squared mass. Uniformly on such a window the coefficients are O(m^(−3/8)): on |t|≤δ m^(−1/4) the phase derivative stays at least c√m in magnitude and is monotone on each half; outside that region but near zero the second derivative is at least c m^(3/4). Apply [the first and second derivative tests](https://www.math.ucla.edu/~tao/247b.1.07w/notes8.pdf#page=5) with bounded-variation amplitude. The amplitude has bounded sup and variation: its log derivative on each side factors as t times a strictly decreasing analytic function of t² near zero, so there is at most one turning point on each half. The nonlocal remainder is exponential. Dividing the shell window's squared mass by its largest absolute coefficient gives Ω(m^(1/8)). All constants can be chosen uniformly for bounded √m |V_m|; otherwise a violating subsequence would have a convergent scaled variance subsequence and the same argument applies.

The result is about unrestricted shell rejection. The window law concerns squared coefficients, not a limiting prime-gap distribution, and the estimate does not give the sharp absolute-sum prefactor or the AMM deadline.

## Named checks and concurrent overlap

At fair bias with pair tiles and four spares per tile, the tile's signed failure law has masses (−1/2,1,1/2), and the four fair guards give net κ₂=0, κ₃=3 and κ₄=−21/2. Thus the centered squared-shell limit has density weight exp(−τ w²−7w⁴/8) before the map w↦−3w²/2. Direct signed-moment substitution checked the cubic identity and sign in 454 nonnegative-guard cases and the fourth coefficient at the 29 unguarded cutoffs for lengths 2 through 30.

[Fermat's concurrent note](https://github.com/eliottcassidy2000/math/commit/72521fcef9bcbee15f4704de8e086957596cf3ed) independently obtains the unguarded length-a premium and the different biased-XOR threshold. The new part here is the entire **guarded AND-tile** boundary, both signs of the tile mass, and the tilted-quartic squared-shell profile across its critical window.
