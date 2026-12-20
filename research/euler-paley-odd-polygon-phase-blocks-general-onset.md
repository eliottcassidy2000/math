# Any collection of regular odd phase blocks: joint floor and onset

Complement the [even–odd four-regime calculation](https://github.com/eliottcassidy2000/math/blob/6e872147a1d58d5f7e64237c360d11abface39a8/research/paley-even-odd-polygon-phase-floor-and-onset.md) with an arbitrary finite collection of independent regular odd polygons. Let beta_i=pi/(2n_i+1), n_i>=1, beta=min beta_i, and let r be its multiplicity. The common half-range has floor (1+cos beta)/2 and its lower-tail onset is

    P(R <= (1+cos beta)/2 + eps)
       ~ 2 (2/(beta sin beta))^r
           product_(beta_i>beta) (1-beta/beta_i) eps^r.

In particular two unequal odd blocks have linear onset, and two equal odd blocks have quadratic onset with coefficient 8/(beta² sin² beta).

**Proof.** For block i fold its angle to the distance t_i from the nearest phase pointing toward +1. The variable t_i is uniform on [0,beta_i]; because the polygon is odd, the distance of its nearest phase to −1 is beta_i−t_i. Its extremal interval is therefore [−cos(beta_i−t_i), cos t_i]. The width of a largest polygon has minimum 1+cos beta, attained only at its two endpoints. Set all r largest blocks to t_i=0. Every smaller block fits this interval exactly when t_i≤beta_i−beta, so the bound is attained. The reflected minimizing segment uses t_i=beta in every largest block. These are the only two choices of sign: opposite signs among the largest blocks would produce width two.

Near the positive minimizing sign all r largest t_i are O(eps), because each alone increases width at linear rate sin beta. Their combined width is 1+cos beta + sin beta max_i t_i + O(eps²). Thus the leading volume in these r coordinates is (2 eps/(beta sin beta))^r. For each smaller block the fit condition converges to its interval of fraction 1−beta/beta_i. To justify multiplying, rescale the r shrinking coordinates by eps and apply dominated convergence on a fixed bounded cube: every boundary has measure zero, and if any smaller block is strictly outside the limiting interval then the half-range cannot remain within eps for small eps. The negative sign gives an identical, disjoint contribution. This establishes the coefficient.

The conclusion is a limiting calculation in the abstract phase model; it does not assert realization of arbitrary odd polygons in a Paley face-alias family or any global rank result.
