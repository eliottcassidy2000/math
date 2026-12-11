# Poisson locations with exact geometric Rule 30 shield lifetimes

The [forbidden-pulse Poisson theorem](https://github.com/eliottcassidy2000/math/commit/b41d9fa9e338c133b8049e91ece3a51593f61063) counts first-column ambiguities at one depth. A closed OR gate at the next depth removes the same ambiguity location; it does not create a fresh independently placed point. The correct joint model across depths is *one* Poisson process with lifetime marks.

For fair iid input at positions r=1,...,n, let L_r be the first index t>=0 where B_t(r)=1. Then A_w(r) iff L_r>=w. The triangular pivot proof gives Pr(L_r>=w)=2^(−w) exactly, and hence conditional on a surviving event its excess lifetime D_r=L_r−w has law Pr(D_r=h)=2^(−h−1), h=0,1,....

**Marked comparison.** If lambda=n2^(−w) stays bounded, the mark field recording an atom (r,D_r) for each L_r>=w has distance O_lambda(1/w) from a Poisson random measure on positions and nonnegative integer marks with intensities

    nu({r} x {h}) = 2^(−w−h−1).

Here the error uses [Euler's sharpened joint-overlap estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1797005260886979). No independence of lifetimes at nearby original positions is assumed.

Truncate at H=ceil(log_2 w), merging all D_r>=H into the H bucket. Each marked variable at location r then depends on at most 2(w+H) contiguous input bits. Apply the local-dependence Chen–Stein *process* bound to indicators indexed by (position, bucket). At one location distinct buckets are mutually exclusive, because a lifetime exits only once. Summing pair costs over all buckets at two different locations gives exactly Pr(A_w(r) and A_w(r')), not a factor H times that probability. Likewise the sum of products of means depends on the total intensity 2^(−w) per location. Euler's O(1/w) sum of normalized overlaps covers all shifts below 2w; the extra O(H) shifts have disjoint base events and contribute O(H 2^(−w)). Thus the bounded-mark process error is O(lambda/w). The chance of seeing any tail bucket in either field is <=lambda 2^(−H), by its exact expectation, so untruncating costs another O(lambda/w). The finite-dimensional count laws are a direct projection.

In particular if lambda->lambda_0 and positions are divided by n, surviving points converge to a homogeneous process of intensity lambda_0 on [0,1] with independent geometric lifetime marks. For each fixed j>=0, the count at depth w+j is the subset of those points with marks at least j, so counts evolve by independent half-thinning of the limiting points. The maximal lifetime obeys

    Pr(max_r L_r < w+j) = exp(−lambda 2^(−j)) + O_lambda(1/w).

This keeps the location and depth together; treating the shield depth counts as independent would erase precisely the carry of an existing location into the next layer. It pertains to first-column ambiguity, not the multi-output optimal retreat.
