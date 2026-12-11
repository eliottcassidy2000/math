# The median Schur doublet has an exact local Plancherel factorization

The [uniform median sampler](https://github.com/eliottcassidy2000/math/commit/d22c334233a4606d9645a4a721793227f95ddd94) nearly factors into uniform shift and uniform partition. For the weight actually seen by the p_1^r probe, the median shift is not uniform. Here is a local factorization for **every fixed interior median shift**, complementing the [global leading mass](schur_doublet_plancherel_mass_frobenius_hook_budget_20261211.md).

Use circumference 30t, winding r=13t+h with 0<=h<=2t, and packet shift s=−u t with 4<u<6, bounded away from the two endpoints. Allow integer s (thus the displayed u can depend on t). Fix one orientation of the signed packet. Write a_1,a_2 for its two forced Frobenius arms, and b_1,b_2 for its two forced legs. For the orientation with positives at 0,4t,6t,10t they are a_1=(10−u)t,a_2=(6−u)t,b_1=(u−1)t−1,b_2=(u−2)t−1. The other orientation has the reflected multiset of lengths at 10−u, up to the usual minus-one convention on legs. Put

    L = (a_1−a_2)(b_1−b_2) / [a_1! a_2! b_1! b_2! Π_(i,j<=2)(a_i+b_j+1)].

Then the sum of Plancherel weights of this oriented packet's legal median completions at that fixed shift is

    (1+o(1)) (r!/h!) L² exp(−2h Σ_(i<=2)(1/a_i+1/b_i)),

uniformly for h<=2t and u in a fixed compact subinterval of (4,6). In particular, conditional on this orientation and shift, its free common partition is asymptotically ordinary Plancherel of size h in total variation. This is a fixed-interior result; it does not compare the global contribution of different shifts and nonmedian completions.

## Exact factorization before taking a limit

A median completion attaches a common charge-zero partition eta of size h, whose Frobenius arms and legs are x_j,y_j. Its support must avoid the four forced arm/leg locations of both members; if any collision occurs discard it. The Frobenius determinant formula for dimensions, applied before and after adjoining the forced arms and legs, gives the exact weight ratio

    w(lambda) / w(eta) = (r!/h!) L² C_eta²,
    C_eta = Π_(i<=2,j<=Durfee(eta)) [(|a_i−x_j| |b_i−y_j|)/((a_i+y_j+1)(x_j+b_i+1))].

This formula remains valid when an eta arm or leg interleaves with one of the forced lengths: absolute Vandermonde factors account for the reorder. The exponential term comes from the common chart, not from treating the two inventories as independent.

For eta with width and height at most t^(2/3), no forced sites collide, and each log factor can be expanded uniformly. Since Σ_j(x_j+y_j+1)=h, one obtains

    log C_eta = −h Σ_i(1/a_i+1/b_i) + O(t^(−1/3)).

The exceptional eta have vanishing Plancherel probability uniformly for h<=2t. For example RSK and a union bound on increasing/decreasing subsequences gives probability at most 2 binomial(h,L0)/L0! for width or height >=L0=ceil(t^(2/3)), which tends to zero uniformly. Moreover C_eta is bounded by a constant on all legal eta at these interior shifts. Factors with a common length at most a_i (respectively b_i) are <=1; the other lengths exceed a fixed multiple of t, so there are only O(1) such entries and their factors are bounded by a constant since h<=2t. Thus the exceptional contribution is negligible both in mass and in total variation, proving both conclusions.

The orientation dependence is already exponential within the interior: up to common terms at scale t, the log of the weight at shift u equals minus twice the sum of alpha log alpha over the four scaled forced lengths alpha. For the displayed orientation the sum is minimized (and the weight maximized) at u=58/13 (differentiate and solve (u−1)(u−2)=(10−u)(6−u)); for the other orientation the optimizer is its reflection 72/13. These are preferred shifts of the interior Plancherel model, not a claim about all off-median shapes.
