# Exact density of the three-site cosine optimum

For the two-bin, three-read discrete cosine model of the [previous proof](https://github.com/eliottcassidy2000/math/blob/fb45ba5d959beab31098b8553b0f572a367658f1/research/hardy-artin-resonance-grid-three-sites-for-two-cosine-bins.md), a third site is necessary at exactly **5.836814955…%** of cutoff indices in natural density, for every fixed positive bin width and envelope parameter. The complement has an optimal repeated interior node, away from a set of asymptotic density zero. This is for independent reads of equal variance and the highest cosine moment as the target, not shared-offset calibration or a Lean arithmetic bound.

## Constants and phase

Let a∈(0,1) solve 2a³+2a=1, g(x)=x²(1−x)², and V₀=(1+2a²)/(2g(a)). Use the cost expansion in the previous note, in mean displacement m and half-separation d of the interior nodes:
```
C = (2−V₀ g″(a))/(2g(a)),
K = C − 4V₀ a⁴/(2g(a)).
```
Then C/3<K<C: for example, a∈(.42,.43) by the cubic, g″(a)<−.9, and a⁴<.035, so (C−K)/C<.14/.9. The exact density is
```
(1−K/C)/2 = 2V₀ a⁴/(2−V₀ g″(a)).
```
The repeat/split threshold is at distance (1+K/C)/4 from the nearer integer in the resonance index. Its appearance here is a curvature comparison, not a quota transition from a blank-read model.

## Why no more distant grid sites improve the comparison

First localize *all* optima, not just two-site competitors. At zero mesh in the limiting polynomial experiment the unique unordered optimum is (a,a,1). One way to see why it has at most two sites: discard any read of zero optimal response f(x)ᵀM⁻¹ e₂, which does not change variance and can be replaced by a strictly improving nonzero-response read. The remaining matrix is invertible since e₂ is not estimable from one nonzero site. At a moving interior optimum the derivative response is zero, and for f(x)=(x,x²) it has at most one root. Thus there is one distinct interior site, with the other at 1; compare the two allocations and differentiate as in the previous note. Compactness and lower semicontinuity of the normalized exact variance now show that every exact grid optimum converges to this unordered tuple. Indeed a grid-rounded limiting design reaches its limiting cost, and every limit of a sequence of optimal designs must be optimal in the continuous limiting problem.

The strict negative derivative in the upper endpoint coordinate persists near (a,a,1), so an exact optimum uses 1 for that coordinate. Let a_N be the exact stationary repeated interior node; as before it differs from a by O(N⁻²). Both interior first derivatives vanish at (a_N,a_N). The strictly positive C and K give a uniform local quadratic lower bound on the excess cost above this reference design. Rounding both reads to the nearest mesh node has excess O(N⁻²), so the optimal interior nodes have displacements O(N⁻¹) in x, equivalently bounded displacements in the resonance index j. This allows the Taylor error below to be taken uniformly for every possible optimum.

In rescaled index coordinates write θ={N/√a_N}. The displacements available at leading order are integers minus θ, measured in one local step (of magnitude asymptotic to 2a^(3/2)/N in x). Divide excess variance by the squared step. Uniformly on bounded index displacements, its limit is the quadratic Q=Cm²+Kd² with m and d now measured in those step units. Put t=min(θ,1−θ).
- A pair of nodes on the same side of the root has |m|≥t. Its best possible value is Ct², by repeating the nearer bracketing node.
- A straddling pair at distance at least two steps has Q≥K. The consecutive straddling pair costs C(1/2−t)²+K/4≤(C+K)/4<K, so no remote straddling pair wins.

Thus, at leading order, split wins iff C(1/2−t)²+K/4<Ct², or t>(1+K/C)/4. Away from any fixed neighborhoods of the two transition phases, the exact model has the same strict comparison for sufficiently large N, by the uniform Taylor estimate. The irrational rotation {N/√a} is uniformly distributed and differs from the exact phase by o(1) modulo one. The exceptional neighborhoods can have arbitrarily small total length, so the natural density is exactly the length of the winning split arc. The two isolated transition phases need no finite-order tie analysis for this claim.
