# Whole projection schedules are signed Ferrers boxes

In the finite scalar-marker regime of the [two-offset budgets](https://github.com/eliottcassidy2000/math/commit/2c9180a0f2ffaa891f638b7964ad2b312416a811), fix p,f,L,s0 and prescribe a finite sequence s0,s1,...,sT with s_(j+1)|s_j. For each prime ℓ|L define aℓ(u)=vℓ(p^u−1), initial cap Cℓ=min(vℓ(L),vℓ((p^f−1)/(p^s0−1))), and for the prescribed path set

l_(j+1)=(vℓ(L)−Σ_{i=0}^j aℓ(s_i))_+,
B_j=Σ_{i=1}^j aℓ(s_i).

The number of norm-closed initial twist parameters realizing exactly this projection path is

N=Σ_{u_0|s_1,...,u_(T−1)|s_T} [∏_j μ(s_(j+1)/u_j)] ∏_{ℓ|L} ℓ^{min(Cℓ, min_j [B_j+l_(j+1)+aℓ(u_j)])}.

Here μ is the usual Möbius function. This counts twist residues rather than distinct group isomorphism classes.

Proof. For an initial clipped δ, the valuation state at the j-th prescribed rung is δ_j=(δ−B_j)_+. The next projection divides u iff every contributing multiplicative order divides u, equivalently (δ_j−l_(j+1))_+≤aℓ(u) for every ℓ. This is the box δ≤B_j+l_(j+1)+aℓ(u). An exact projection equal to s_(j+1) is the Möbius alternating sum of these divisor predicates, which works even when the actual next projection does not divide s_(j+1): in that case all predicates vanish. Evaluate every factor on the hypothetical prescribed sequence; the product is one precisely when the first step and all subsequent steps match, by induction, and zero otherwise. Intersect the boxes and initial norm cap by taking coordinate minima. Since the local twist weights are φ(ℓ^δ), their sum for δ≤c is ℓ^c. Independence via CRT now gives the formula.

A signed-box dynamic program can combine identical box caps after each step, with scalar coefficient addition and intersection by coordinate min. It never enumerates initial twist units. Endpoints, full order histories (the l values are fixed by the projection history), and fixed-length path counts can thus be evaluated exactly. This is a finite mathematical census, not a general halting encoding.

Replay: p=3,5,7, f=2..8, up to first 25 divisors L of Q, all initial s|f, all allowed valuation vectors. 2,497 explicit weighted initial deficits, 944 distinct observed paths across instances, each of five transitions; all Möbius counts agree exactly. Box weights computed solely via prime powers, independent of the direct weighted trajectory enumeration. 

Structural roots: earlier divisor-board Möbius inversion; Zeckendorf/Ferrers carry gates (coordinate minima); signed Catalan budget margins. The named projection path plays the role of named phase in the peer renewal-clock census, but the law is discrete and exact rather than asymptotic.
