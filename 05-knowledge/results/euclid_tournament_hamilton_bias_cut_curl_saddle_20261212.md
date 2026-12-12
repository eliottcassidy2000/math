# Rank bias and cyclic bias push expected Hamilton counts in opposite directions

This is a probabilistic companion to the [Session 234 integer cycle dictionary](https://github.com/eliottcassidy2000/math/commit/dff96646fbe1fc5c052c735d9d41f74c006467a3/05-knowledge/results/euclid_session234_exact_hamilton_defect_cycle_expansion_20261212.md). Orient each unordered pair independently with probability p_(uv) for u→v, so p_(uv)+p_(vu)=1. The expected Hamilton-path count is the weighted partition function of vertex-disjoint odd directed cycles, with each cycle weighted by twice the product of its arc probabilities. Unused vertices have weight one. The proof of the walk determinant identity works unchanged for weighted arcs; the weighted complement-converse is identical to the original matrix off diagonal, so only odd cycle factors survive. Equivalently, average the ordinary tournament cycle formula, since disjoint cycles use independent orientation choices.

## Gradient odds: the unbiased count is the global maximum

In the [Bradley–Terry paired-comparison model](https://doi.org/10.1093/biomet/39.3-4.324), write positive strengths x_i, so p_(uv)=x_u/(x_u+x_v). Around any directed cycle of length l,

    product_(u→v in c) p_(uv)
      = product_(u in c) x_u / product_(u→v in c) (x_u+x_v)
      <= 2^(-l).

This follows by multiplying x_u+x_v>=2 sqrt(x_u x_v). The partition function is nonnegative and increases in each cycle weight. Hence E H <= n!/2^(n-1), the unbiased value from direct path averaging. For n>=3 equality requires equal strengths: an unequal pair lies in a directed triangle term, of strictly smaller product. If x_i=exp(t z_i), each cycle factor is 2^(-l) times the product of sech(t(z_u-z_v)/2), so the expectation strictly decreases as t runs over positive values unless all z_i are equal. As t goes to infinity, ties form independent fair tournaments with fully ordered cross-blocks, so the limit is the product over equal-strength groups of their unbiased path counts. In particular it tends to one for distinct z_i. This result is not a universal maximizer among arbitrary cyclic bias patterns.

## Local cut/curl decomposition for arbitrary log odds

Let theta_(uv)=-theta_(vu), use p_(uv)(t)=1/(1+exp(-t theta_(uv))), and write div(theta)_u=sum_(v!=u) theta_(uv). Give edge fields squared norm sum_(u<v) theta_(uv)^2. The exact second-order expansion relative to the fair value is

    E H(t) / (n!/2^(n-1))
      = 1 + t^2 [ 2||theta||^2 - ||div(theta)||^2 ] / [4n(n-1)]
          + O_theta(t^4).

To see this, average the path product over a uniform random vertex order, dividing by 2^(-(n-1)). Each factor is 1+t theta_(uv)/2+O_theta(t^3), with zero quadratic term. Path reversal makes the expectation even. Two nonadjacent path edges have zero cross moment, swapping the vertices in one pair while holding the other pair's positions fixed. Two adjacent edges contribute the sum of theta_(uv)theta_(vw) over distinct u,v,w, divided by n(n-1)(n-2). At each middle vertex v this sum is -(div theta)_v^2 plus the incident sum of squares; summing v gives 2||theta||^2-||div theta||^2. There are n-2 adjacent pairs of path edges, which proves the formula. At n=2 the coefficient vanishes as the count is always one.

Thus the uniform matrix is a saddle for n>=3: nonzero divergence-free cyclic directions increase expected H to second order, whereas a scalar-strength gradient theta_(uv)=z_u-z_v decreases it with coefficient -(n-2) sum_u (z_u-mean(z))^2/[4(n-1)]. In the orthogonal decomposition into gradient and divergence-free parts, the quadratic cross term vanishes. This quantifies two genuinely different ways an edge-probability matrix can move away from a fair tournament, not a construction achieving any prescribed integer Hamilton path count.
