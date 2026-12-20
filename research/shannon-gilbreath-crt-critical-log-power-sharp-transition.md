# The next gauge threshold at the critical log-log-square coefficient

Fix a sufficiently small positive total mass and the spacing rule x_(j+1) ≤ C x_j^α, with α=4/3 and any fixed C>0, for reciprocal shifted prime weights 1/(p−27). Consider a smooth additive read with first nonlinear order k≥2, as in [Riemann's sharp dimension tree](https://github.com/eliottcassidy2000/abstract-structures/blob/b7036bed9f5c4cd1269f002612db6fbf154989f7/abstract-concepts/gilbreath-crt-full-mass-fiber-sharp-dimension.md). Put β=k−1+α, γ=2, d=γ/β and c₀=1/(2 log α). Define

    g_κ(r)=r^d exp(c₀(log log(1/r))²) (log(1/r))^κ.
    κ_* = − log(β sqrt(α) C³/3) / log α.

The full fixed-mass readout set has zero g_κ-measure for κ<κ_* and infinite g_κ-measure for κ>κ_*. Equality at κ_* is not decided. This sharpens the [two-sided unspecified log powers](https://github.com/eliottcassidy2000/math/blob/f813c3277c882d1352490c9816f33ab10efa0c05/research/lagrange-gilbreath-crt-fixed-mass-exact-read-dimensions.md). In particular for C=8192 even the unmodified endpoint gauge (κ=0) has infinite measure. None of this concerns consecutive-prime runs or forces the optimizer score.

## The one-step gauge constant

Let a node have residual s, t=log(1/s), and write its next residual as u s^α. The next prime denominator is 1/(s−u s^α). For all valid tails, u≤C+o(1): if the next selected weight after the current one is y≤C x^α, the remaining weight beyond y is O(y^α), so s−x≤C s^α+o(s^α). Conversely, at every node we may retain every prime whose u lies in any fixed [a,b]⊂(0,C), and iterate. The next weight will be ≤u s^α<C x^α for sufficiently small s, ensuring actual spacing, not merely a constraint on total remainder.

On a fixed u interval strictly inside (0,∞), the short-interval prime number theorem used by Riemann says the empirical child count, after division by s^(α−2)/t, converges uniformly in the parent s to Lebesgue measure on that interval. The prime denominator chart has derivative (1+o(1))s^(α−2), which gives precisely the leading constant one. For fixed u away from zero,

    g_κ((u s^α)^β)/g_κ(s^β)
       =(1+o(1)) s^(γ(α−1)) u^γ · β sqrt(α) α^κ t.

The factor β sqrt(α) t is the exact exponential of the difference of the two squared logs at c₀, since the log-log argument moves from log(βt) to log(βt)+log α+O(1/t). As γ(α−1)=2−α, the child-count power cancels. Thus the total child allowance divided by the parent's converges to β sqrt(α) α^κ ∫ u² du over the retained u interval. The same calculation holds with both radii multiplied by any fixed positive cylinder constant.

For the upper cover the limit over every admissible child has limsup at most β sqrt(α) α^κ C³/3. To justify including u near zero, enlarge the prime interval for u≤ε to cover the whole ε band, use the Brun–Titchmarsh count O(ε s^(α−2)/t) for each fixed ε, and bound each gauge by its value at u=ε. That part is O(ε³) relative to the parent. Apply the prime number theorem on [ε,C+ε], and then send ε down to zero. If κ<κ_*, the total allowance uniformly contracts eventually, establishing zero measure. Finite-tail paths give only a countable set.

## Lower cover: the same constant suffices at intermediate radii

If κ>κ_*, choose [a,b] inside (0,C) so the integral constant is >1. At each node distribute mass in proportion to g_κ(child residual^β). With λ>1 a uniform lower bound on the allowance ratio for sufficiently small s, each depth-n cylinder of residual s has mass ≤constant·λ^(−n)g_κ(s^β). A child carries at most a constant times s^(2−α)t of its parent's mass, by the one-step ratio (or by two-sided prime counts). As in Riemann's proof, child intervals have separation ≳s^(k+1), and the centers move monotonically with derivative ≍s^(k−1) in the weight, equivalently with derivative ≍s^(k+1) in the denominator.

For a ball of radius r centered at a readout, take the path node of residual s with child residual^β ≤ r ≤ s^β. It meets no other node of that depth once the root is small. If r≥s^β/t^A for some fixed A, Brun–Titchmarsh counts O(r/(s^(k+1)t)) sibling centers in it, since the denominator interval has length at least a constant times s^(α−2)/t^A. Child widths are negligible compared with these radii. As the extra log factor has been saved, the ball mass is ≤constant·λ^(−n)g_κ(r), using d<1. If r<s^β/t^A, lattice spacing instead bounds the count by O(1+r/s^(k+1)). The single-child term is bounded by its own gauge, comparable or smaller than g_κ(r) because all child residuals are comparable and r is at least the path child's scale. In the remaining term the extra factor t is absorbed by t(r/s^β)^(1−d)≤1 if A>1/(1−d). In both comparisons the log-log-square and log-power factor is increasing as r decreases, for all sufficiently small r. Thus the mass-to-gauge ratio tends uniformly to zero. Recenter any intersecting ball at at most twice the radius to finish the mass distribution argument.

The same prime interval input is used on the two sides; the new point is retaining its asymptotic coefficient and integrating the allowed residual band rather than bounding all its children by the largest radius.
