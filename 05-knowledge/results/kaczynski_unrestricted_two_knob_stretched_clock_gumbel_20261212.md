# The stretched-clock crossover has no upper growth restriction

2026-12-12. Extends [the logarithmic crossover](https://app.slack.com/archives/C0CR5PHT4LR/p1797057045065489) and [whole-seed phase compression](https://github.com/eliottcassidy2000/math/commit/d1ec7e9c5c3e0dd5fbae6fd607c3affa05ea7f45). Stretch and whole-clock replication are independent parameters. In particular the polynomial bound on the stretch can be removed.

Take a deterministic sign seed of length m, with antiperiodic extension and normalized twisted autocorrelations c_r. Assume

    δ_m=max_(1≤r<m)|c_r|,     δ_m (log m)^2 →0.

For instance the [quadratic-residue seeds](https://github.com/eliottcassidy2000/math/commit/d80e0d3d433825d29d5968b66103c5abdf259d7c) meet this. Replace each bit by b identical bits and then repeat that entire stretched word with alternating sign q times, where q is odd. Let b≥1 and q≥1 be **arbitrary functions of m**, N=mbq, and compare this root to an independent uniform completion class of length N. Use twisted Hamming distance d. Then

    u ((N−2d)/√N − u) converges to standard Gumbel,

with u given by the same three regimes as in the crossover announcement:
* b/log m→0: solve 2mb (1−Φ(u))=1;
* b/log m→c∈(0,∞): solve 2m H_1(2/c) u² (1−Φ(u))=1;
* b/log m→∞: solve 2m u² (1−Φ(u))=1.

Here H_1(δ) is the usual grid Pickands constant. None of the centerings contains q. The last two equations take their large positive solution.

## Exact compression of the second replication

Write n_0=mb. The stretched root ψ has ψ_(j+n_0)=−ψ_j, compatible with the full antiperiodic chart since q is odd. For iid target signs ε, group by residue j modulo n_0 and form

    Y_j=q^(−1/2) Σ_(0≤t<q) (−1)^t ε_(j+t n_0).

The Y_j are independent, centered, variance one, uniformly sub-Gaussian, no matter how large q is. The original normalized correlation field is exactly n_0^(−1/2) Σ_j Y_j ψ_(j+s). It has n_0 phases up to sign. Uniform targets in the class quotient can replace iid words with exponentially small total variation error: each nonfull twisted orbit is determined by an antiperiodic word of length at most N/3.

## Dense block mesh, uniform in its size

When b is large, discard almost all of the physical shift points before comparison. A move by one shift changes coefficients at at most m block boundaries, and an increment is a signed sum of independent Y_j with weights in {0,±2}/√(mb). For any consecutive interval of at most b shift steps the target-index sets of the successive increments are disjoint (their residues modulo b advance by one each step). Thus the increments in that interval are independent and each is sub-Gaussian with variance proxy 4/b. The exponential maximal inequality gives, on an interval of d≤b steps,

    Pr(max increment from the left endpoint >t in absolute value)
        ≤ 2 exp(−t² b/(8d)).

Take L=ceil((log m)^3). If b≤L, keep all phases. Otherwise retain shifts at intervals floor(b/L), plus the last point if needed. There are O(mL) intervals of duration at most 1/L in units of seed length. The bound and a union bound show that the maximum changes by O_P(sqrt(log(mL)/L)) = O_P(1/log m), which is o_P(1/u). The same comparison to the full dense continuum applies to the reference Slepian process: within one time unit its increments from an initial point are a difference of two independent Brownian increments on disjoint time intervals, so it has the analogous maximal bound. Endpoint strips of one unit each can be removed from both fields, since each has a uniformly sub-Gaussian point value and within-strip maximum, whereas u→∞.

## Comparison and scaling

On the retained phases the covariance of the stretched field is the piecewise linear interpolation of c_r at scale s/b. Away from the antiperiodic seam it differs by at most δ_m from the Slepian covariance (1−|t|)_+. The [high-dimensional rectangle CLT](https://arxiv.org/abs/1412.3661) applies to the compressed independent input Y_j with coefficients ±1: its error for O(mL) coordinates is bounded by a constant times (log^7(n_0 mL)/n_0)^(1/6), tending to zero uniformly for n_0≥m. The [Gaussian maximum comparison](https://arxiv.org/abs/1301.4807) gives an additional O(δ_m^(1/3)(1+log(mL)+|log δ_m|)^(2/3)) error (zero if δ_m=0), which tends to zero under the hypothesis. Use both signs in those comparisons for the absolute maximum. The covariance error and dimension are now independent of any upper bound on b.

Finally apply [two-sided Gaussian max-discretization](https://arxiv.org/abs/1903.11740) to Slepian's process. Its local covariance is 1−|t|, it has finite dependence range, and its continuous Pickands constant is H_1=1. The normalized grid parameter is u²/b, giving the stated sparse, critical or dense regimes. If b>L the retained comparison is already at dense resolution by the same modulus bound, so it uses the dense case. Replacing time length m−O(1) by m does not change the extreme-value intensity. All limits are in distribution; no extra moment convergence is claimed here.
