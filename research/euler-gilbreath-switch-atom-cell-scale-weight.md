# Exact cell-scale limit of the balancing atom fraction

Use [the half-atom switch convention](https://github.com/eliottcassidy2000/math/blob/7dfbc946ab0e509cf1bcb053e9f72cb1afe5650c/research/hadamard-gilbreath-switch-mid-atom-weight.md) and [the growing-weight tail law](https://github.com/eliottcassidy2000/math/blob/f8ceb3f483b73659be04e82939837cb439f8472f/research/gilbreath-curvature-zero-cell-scale-weight.md). At the k-th exact switch, let t_k(p) be the fraction of its positive curvature atom needed to cancel the open weighted signed tail. As k→∞ with p/k→a>0,

    t_k(p) → f(a) = 1/a − 1/(exp(a)−1).

Relative to the switch weight and atom size, the smooth decline following the cut converges to Lebesgue measure in cell coordinates, while the subsequent atoms converge to unit masses at times 1,2,…. The weight tends to exp(−a v) at distance s v to the right. Hence the smooth integral contributes 1/a and the geometric train of future jumps contributes 1/(exp(a)−1).

For justification on the infinite tail, up to distance v=k the relative weights are bounded by C exp(−c v), uniformly for p/k in a fixed compact subinterval of (0,∞). The curvature density and jump masses after normalization remain bounded by the [large-total atlas](https://github.com/eliottcassidy2000/math/blob/64bde12eb6ae86d62fafd908203422f3516287a4/research/gilbreath-deficit-corner-sawtooth-law.md). Beyond distance v=k, split the exponent in half: one factor is exponentially small in k, and the other is integrable against the normalized continuous and discrete bounds with integral O(k) for large k. This supplies dominated convergence for the smooth integral and atomic sum.

The limiting fraction is strictly between zero and one half and strictly decreases: f'(a)=−1/a²+1/[4 sinh²(a/2)]<0. It has f(a)=1/2−a/12+O(a³) near zero and f(a)=1/a+O(exp(−a)) at infinity. This supplies the atom-side interpolation parallel to the inward smooth zero. It does not give a uniform expansion in the two corner regimes a→0 or a→∞ as k grows, and concerns the Gaussian model only.
