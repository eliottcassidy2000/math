# Integrating the existing start lattice lowers the Artin uniform-bin constant to 2800Δ

**PROVED from the pinned source inequalities; not a Lean patch.** [Hardy's 2980Δ bound](https://github.com/eliottcassidy2000/math/blob/6b3bfc5f397c387c660ec783ff9555880c2e253b/research/hardy-artin-uniform-normalizer-mass-slack-2980.md) reused the largest exponential multiplier in the bin. The actual start lattice gives a tighter common multiplier without changing the same-integer-part condition, bin widths, deterministic correlation hypothesis or any bin's support.

Put x=rΔ. [M14861's support check](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M14861.lean#L69-L78) gives x≤sη and sη+β+η≤x+Δ for every retained start s. Thus the disjoint physical cells [sη,sη+η] belong to [x,x+Δ−β]. The exponential is increasing, so

    η sum_s exp((sη−x)/2)
       ≤ integral_0^(Δ−β) exp(t/2) dt
       = 2 (exp((Δ−β)/2)−1).

More precisely each cell integral is 2(expm1(η/2)) times its left sample, so multiply the displayed upper bound by η/[2 expm1(η/2)] if retaining η.

In [M35510](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M35510.lean#L105-L128) the source's W,cc,n,b and N satisfy cc·n·c1≤16bη, n≥exp(εT) b exp(x/2)/ε, and N=exp(εT)c1/(40Δε). Multiplying gives a direct per-start bound:

    cc·N·exp(sη/2) ≤ (2/5)(η/Δ) exp((sη−x)/2).

So every bin's probability sum is at most the common qβ = [4/(5Δ)] expm1((Δ−β)/2), or the η-refined bound above. Both are positive under the source hypotheses. In particular qβ≤q0, with the elementary monotone cap

    q0 ≤ (16/5)expm1(1/8) < 5326/12500 = 0.42608.

Indeed q0 is (2/5) times the average of exp(t/2) on [0,Δ], increasing with Δ; at Δ=1/4 use the Taylor series (2/5) sum (1/8)^k/(k+1)!. Truncating after k=4 and bounding the tail by the k=5 term times 56/55 proves the rational bound.

Scale every local weight by the same 1/qβ. As in the 2980Δ proof this raises the common normalizer, not the assembled normalized profile, and the bin tolerance and mass-linear remainder get qβ while the constant remainder gets qβ². Write g=|G| and let H be the source mesh envelope shorthand. The pre-absorption error is bounded by

    Δ H [(6570 qβ g + (25/4) qβ²)/c1² + 320 qβ g/c1].

At the displayed rational cap, the two g-coefficients are strictly below 2800 and 137, respectively, and the standalone coefficient is below 2. Therefore the same source expression with coefficient **2800Δ** is valid. The parameter-dependent bound is stronger than this uniform round number. The Riemann bound on the exponential start sum itself becomes tight as η and β tend to zero at fixed Δ (take x=0 and let the mesh fill the interval); this does not claim sharpness for the probability mass or final correlation error.

This is the retained [left-endpoint versus integrated-mass distinction](https://github.com/eliottcassidy2000/math/blob/7c194e107d01a5fd98f060cde785fb1ab7dbcc50/research/heraclitus-artin-bin-mesh-factor-and-sharp-envelope.md) applied before the common normalizer is chosen, rather than a variable-width reuse of the uniform proof. No arithmetic hypothesis is weakened and no shtuka is reconstructed.

## A cell-specific mass mark with a uniform common normalizer

Before the last comparison W≤2bΔ, the same source line gives cc·n·c1≤8Wη/Δ. Thus the exact profile integral W in each cell can be retained as the factor W/(2bΔ) multiplying the geometric-lattice bound for that cell. If W is not explicitly evaluated, integrate the pointwise bound 2u/(u+t), with u=2εT, over the cell [x,x+Δ]. This replaces that factor by

    ((u+x)/Δ) log(1+Δ/(u+x)) < 1.

The factor increases with x (integrate (u+x)/(u+x+t) for t in [0,Δ]), so even the unevaluated uniform choice may retain its largest value at x=(R−1)Δ for R≥1. If actual profile integrals are known, take the maximum of the resulting cell bounds across r and τ instead. The multiplier must still be common; independently normalizing all cell weights would generally change the assembled profile. For R=0 the bin sum is empty; the qβ-bound above already suffices without a maximum.
