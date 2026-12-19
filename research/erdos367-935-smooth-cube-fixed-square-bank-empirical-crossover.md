# A fixed square bank preserves the cubic sampling range at crossover

For k fixed offsets, let P and V be the sitewise products of the square-powerful and cubic-powerful parts. Put S=P/V and let c>0 be fixed. The [all-width breakpoints](https://github.com/eliottcassidy2000/math/blob/32adc7a2d3c4718bf201f9b14ac7d2fefde05ad8/research/erdos367-935-square-cube-all-width-crossover-breakpoints.md) come from the discrete star law for S. The following finite-sample lower bound retains that law while paying only for the cubic total-variation discrepancy.

Let d_X denote the proportion of starts in [X,2X], and d the full Haar probability. For U=X^a with 0<a<1, define

    F_k(v) = (k−1)! ρ^{*k}(v) / v^(k−1),

where ρ is Dickman's function. Then

    liminf_X d_X(P≥cU, V≥U) / d(P≥cU, V≥U)
      ≥ F_k( a / (3(1−a)) ).

In particular the lower-bound fraction is **one through a=3/4**, including the endpoint. It is a one-sided lower bound for the full empirical event. We do not prove a matching upper bound, or a statement about the largest individual window.

## A smooth cube and one fixed square bank

Fix a prime bound B independently of X, and let S_B keep exact-square factors only at primes p≤B. This is known from the start residue modulo ∏_(p≤B) p³. Let V_Y keep cubic-powerful factors only at primes p≤Y, with Y=X^θ, where **θ<1−a**. At every physical start,

    V≥V_Y,    P≥S_B V_Y.

There is no double-counting at primes in both banks: a site of valuation exactly two contributes only to S_B, and a site of valuation at least three contributes only to the cubic factor. So the proxy mixed event `S_B V_Y≥cU, V_Y≥U` is a subset of the true event. Crucially the proxy reads the cubic vector with only a fixed additional congruence label. The [prime-truncated marked-vector bound, including fixed labels](https://github.com/eliottcassidy2000/math/blob/8636b4e617feb659bc69c036740fb369f80d141b/research/gauss-erdos-higher-powerful-and-smooth-window-box-rates.md) gives discrepancy O_(B,ε)(X^(−(2/3)(1−θ)+ε)). This is little-o of U^(−2/3)(log U)^(k−1) because θ<1−a. Taking a growing square bank at this step would not be justified by that fixed-label bound.

## The label and Pareto factor survive the smooth restriction

For clarity, fix a label b modulo ∏_(p≤B) p³ and a fixed w≥1. Use the [marked cubic Dickman simplex](https://github.com/eliottcassidy2000/math/blob/0935ac20c2e3c8d7d7bfbffaef56184ea7211e4e/research/erdos367-935-prime-truncated-dickman-simplex.md), now keeping the label. Its proof uses an absolutely summable signed residual in norm weighted by V^(2/3). For p≤B, replace the unlabelled local cubic law by its subprobability on the specified residue; the same multiplication by the inverse cubic carrier gives a finite weighted norm. At all other primes the usual summable cancellation holds. Thus fixing the label changes only the residual moment: its normalized ratio to the original moment is the star-law probability of b, since the inverse carrier factors cancel in that ratio. For every fixed residual atom the smooth carrier threshold is multiplied by a fixed factor, and its normalized log allocations are shifted by o(1). The same weighted majorant handles the whole signed residual.

Consequently the label distribution under V_Y≥U is exactly the full cubic-tilted distribution in the limit. Changing the threshold from U to wU multiplies the main term by w^(−2/3) and does not change log(U^(1/3))/log Y in the limit. In particular the overshoot is independent of the label. The macro site allocations can still be biased by the Dickman density; the fixed label is independent of those allocations too. Summing the finitely many labels at w=max(1,c/S_B) yields the exact proxy asymptotic

    d_X(S_B V_Y≥cU, V_Y≥U) / d(V≥U)
      → F_k(a/(3θ)) E_*[min(1,(S_B/c)^(2/3))].

The same leading limit holds for the Haar proxy. It preserves the discrete square/cube profile even where the smooth restriction already biases the cubic allocations. In the ideal growing-cutoff Haar limit the same argument works with the full S in place of S_B: retain S itself as a residual mark in the weighted-norm limit, or sum the exact-square labels by total-variation tightness as in the [untruncated crossover proof](https://github.com/eliottcassidy2000/math/blob/1a950b752694f34610cee0dab7b037bbc303720b/research/riemann-erdos367-935-square-cube-critical-crossover.md).

## Remove the bank after the sample limit

By the cubic-tilted law, S_B increases to a finite S almost surely, and the expectation above increases to the full crossover G_k(c)>0. First apply the lower bound for each fixed B, then take B→∞. Divide by the full Haar mixed main term G_k(c)d(V≥U), and take θ→(1−a) from below using continuity of F_k. This proves the claimed liminf and does not interchange X with a growing square bank. Since F_k(v)=1 for 0<v≤1, the one-sided range through a=3/4 follows. The arithmetic breakpoints are preserved by this approximation, unlike a model that replaces the discrete square register by a continuous log share.
