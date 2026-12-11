# The terminal phase stays fair at a larger scale than the whole low-phase tape

2026-12-11. This follows the [weak-tilt terminal-phase result](https://github.com/eliottcassidy2000/math/commit/4f7733ce6e605a80ce73aaf8a12e5988513c548e) and [growing-compression low-tape threshold](https://github.com/eliottcassidy2000/math/commit/cf115cc39274eaca40621f2542f3b98b05412526/05-knowledge/results/riemann_rule30_growing_compression_low_phase_physical_budget_20261211.md). The thresholds differ by a square root of the number of observations.

Let n iid uniform gaps in {1,…,P} be conditioned to fit H=floor(n E_z G). Put z=e^(−θ/P), S=P/θ, and let D=H−ΣG_i be the unused physical slack. Assume S→∞, n→∞, and min(θ,1)√n→∞. The latter includes fixed positive tilt, diverging tilt with S→∞, and weak tilts beyond the central-limit window. Then

    Law(D | fits) = Geo_0(1−z) + o_TV(1).

Consequently the terminal phase on any retained modulus q has total variation from uniform tending to zero if q/S→0 and to one if q/S→∞. If q/S→α in (0,∞), its limiting TV is

    [1/(1−e^(−α))] − [1+log(α/(1−e^(−α)))]/α.

Here terminal phase means the terminal row mod q (equivalently H−D mod q). For strong compression S∼H/n, so a *single terminal phase* is fair for q≪H/n. By contrast the *whole projected phase tape* requires q≪H/n^(3/2). This is not a full-mask Hamilton approximation.

## Slack and the wrapped law

Under the product z-tilt, let σ be the standard deviation of one gap and write p_n for the lattice mass function of the tilted sum. The original conditional slack law is proportional to z^d p_n(H−d) for d≥0. In this family σ is comparable to min(P,S). If θ stays bounded, use the geometric characteristic function on scale P (near θ=0 it converges to the uniform law); if θ→∞, use scale S (it converges to an exponential law). In both cases the uniform lattice local CLT and the pointwise bound O(1/(σ√n)) follow from the same Fourier splitting as in the linked low-tape result. For θ near zero the same bound for the geometric sum follows by taking its normalized finite-sum limit, or by bounding the denominator using |sin(t/2)| while the normalizing sum is comparable to P.

A slack sampled from Geo_0(1−z) is O_P(S)=o_P(σ√n) by the assumed tilt condition. Therefore σ√(2πn) p_n(H−D) tends to one in L¹ under that geometric law by the local limit and the uniform bound. Normalizing the density proves the TV statement. In the special case H≤P the exact unconditional counting identity on the accepted sample space is Pr(D≥d | fits)=binom(H−d,n)/binom(H,n); it gives the same exponential slack scale when H/n→∞ and n→∞.

Modulo q the geometric comparison has probabilities (1−z) z^d/(1−z^q), 0≤d<q. If q=o(S), these are uniformly 1/q times 1+o(1). If q≫S, a bounded multiple of S residues captures arbitrarily high probability but vanishing uniform mass. At q/S→α, the Riemann-sum density on [0,1] is f_α(x)=α exp(−αx)/(1−exp(−α)). Its single crossing with density one is x*=log(α/(1−exp(−α)))/α. Integrate f_α−1 below x* to get the displayed formula.

## A joint statement that retains the low tape

In the deep-compression range of the linked threshold result, write P=QK and B=K/θ→∞, and use G_i=V_i+QW_i. The entire low phase tape is a bijective transform of the V-tape. Write D=QJ+r(V), where r(V)=H−ΣV_i mod Q taken in [0,Q). The joint law of (V,J) given feasibility is o(1) in TV from independent tilted low digits and an independent Geo_0(1−exp(−1/B)) for J. To see this, keep j as a random variable in the earlier density-ratio proof: the product comparison density is multiplied by z^r p_n^W(floor((H−ΣV_i)/Q)−j). Its argument differs from the mean by O_P(√n+B), negligible on scale B√n. The same uniform local limit gives L¹ convergence of the normalized ratio to one.

Although the absolute slack contains the last low phase exactly, it is asymptotically independent of the *first n−1* low phases in total variation. Indeed given their corresponding digits the residue r(V) is a shift of the last tilted digit, within O(1/B) of uniform because its weights vary only by exp(1/B). This is true even if the first n−1 low phases collectively have almost maximal distance from iid uniform. Pairing independent J with a uniform last residue is itself within O(1/B) of full geometric slack, since the geometric remainder weights differ from uniform only by that same order. This locates the phase-memory loss at the last coordinate, not in a uniform approximation to the whole path.
