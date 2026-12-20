# Exact leading price for an approximated tangent-cell switch

The [switch budget](https://github.com/eliottcassidy2000/math/blob/f2a103a1d4e55fb87a9c7ea2a1a6ef983d92bb1c/research/gilbreath-tangent-tail-sixth-order-and-switch-budget.md) bounds the error from using a truncated odd series for the dividing point. There is also an exact leading constant and sign.

In the centered notation of [the parity proof](https://github.com/eliottcassidy2000/math/blob/fd7c4c528499a129b12154883298cc880f7e6c88/research/euler-gilbreath-tangent-kernel-all-order-parity.md), let α=−s²Δ''(s)/2>0, h=1/(k+1/2), and v₀(h) be the true switch. Replace it by v₀(h)+δ(h), with δ(h)=c h^r+O(h^(r+1)), r≥1 and c≠0. Form the normalized cell integral I_p by integrating the two branches in v against (1+hv)^(-p−2), before multiplying by the outside dimensional factor. Then the replacement *increases* that integral by

    α c² h^(2r+1) + O(h^(2r+2)).

Indeed the branch difference vanishes at the actual switch and its derivative there is 2αh+O(h²). Both facts are exact first-order consequences of the analytic branches. The integrand difference over the misplaced strip is 2αh |v−v₀| to first order; the weight tends uniformly to one. Integrating over a strip of length |δ| gives αh δ² as claimed. The cost is positive for either sign of the boundary error, because on the strip the approximation chose the larger of the two branch deficits.

It follows that the signed weighted tail calculated with this approximate switch, minus its true value, is

    −[α s^(-p−1) p(p+1)c²/(p+2r+2)] k^(-p−2r−2)
      + O_p(k^(-p−2r−3)).

Multiply the cell error by −p(p+1)s^(-p−1)n^(-p−2) and sum over n=k+1/2,k+3/2,… by midpoint integration. If the approximate switch itself is odd, reflection improves both stated remainders by one inverse power. In particular, stopping just before any nonzero odd switch coefficient gives a correction of known sign and known square amplitude, not only a bound on which order it can enter.

This is a Gaussian coefficient calculation, not a prime estimate.
