# Typical nested tower height has a log-log correction and a one/two-integer window

Sharpen [Riemann's square-root-log law](https://github.com/eliottcassidy2000/math/blob/ed23b1bc9c2e925e5c6c56ba329624e9ed7b523d/research/riemann-marked-tower-typical-nested-height-root-log.md) for a uniformly sampled one-tag nested bank on exactly n leaves. Let t=t_n be its mean-size Boltzmann parameter, ρ the root ζ(ρ)=2, and set

    b = sqrt(2ρ log₂(1/t)),
    c_n = b + log₂ b − ρ − 1/2 − log₂ e.

For every fixed ε>0, with probability tending to one,

    floor(c_n−ε) ≤ H_n < ceil(c_n+ε).

In particular, if the center stays a fixed distance from an integer, the height equals floor(c_n) with probability tending to one; near an integer only the adjacent heights can remain. This leaves open the probabilities in the transition window where c_n approaches an integer. The t in the centering can equivalently be replaced by n^(−1/(ρ+1)), since this changes b by O(1/b) and the center by o(1).

## Upper witness count at the correct scale

Use Riemann's Boltzmann law and the uniform local estimate on conditioning after removing the O(h) named witness types. A height-h witness starts at a type of weight w with multiplicity a≥2, followed by h−1 named parked types of weights aw,2aw,...,2^(h−2)aw. Set y=taw2^(h−2). At the source, the exact multiplicity probability is at most tw=y/(a2^(h−2)). At a parked weight with scaled value x it is (1−e^(−x))e^(−x)≤x e^(−x). Multiplying, the witness probability is bounded by

    [2^(−(h−1)(h−2)/2) / (a·2^(h−2))]
        · y^h exp(−β_h y),     β_h=2−2^(2−h).

Count source types by A(W)=O(W^ρ), from the ordered-arity-list theorem used by Riemann. Write d=ta2^(h−2). The sum of f(dw) over all source types, with f(y)=y^h e^(−β_h y), is at most a constant times d^(−ρ) Γ(h+ρ+1)/β_h^(h+ρ): integrate by parts against A(y/d), discard the increasing part of f, and use −f'≤β_h f on the decreasing part. The sum over a converges by Σ a^(−ρ−1)<∞. With h comparable to b, Stirling yields the upper bound for the logarithm of the expected witness count

    ρ log(1/t) − (log 2) h²/2 + h log h
      − [1+(ρ+1/2)log 2] h + o(h).               (∗)

Every displayed log except log₂ is natural. The extra h log h comes from the saddle near y=h/2, not y=O(1). Exact-size conditioning multiplies each individual witness probability by at most a constant via the removed-type point-mass bound.

## Disjoint binary witnesses attain (∗) at logarithmic precision

Use only a=2, and initial types not beginning with 2. Their parked rays are disjoint. Choose source weights for which h/2≤y≤(1+η)h/2, for any fixed small η>0. The ordered-factorization summatory asymptotic gives Θ_η((h/(t2^h))^ρ) such sources: lists beginning with 2 remove a fixed fraction 2^(−ρ) in this interval. At the source the probability of exactly two is bounded below by a fixed multiple of tw. For the parked types, the product of the correction factors (1−e^(−x))/x with x=y/2^j has logarithm −O((log h)²). Indeed the O(log h) terms with x≥1 each cost O(log h), while the sum of the smaller x is O(1) and each ratio is at least e^(−x). Retain the exact exponential exp(−β_h y) in the product. In this y interval log(y^h e^(−β_h y)) is at least h log(h/2)−h−O(ηh)−o(h). Combining, the independent binary witness mean has logarithm at least the right side of (∗) minus O(ηh); taking arbitrarily small fixed η proves matching lower precision o(h).

Finally h=b+log₂ b+c with bounded c makes (∗) equal to

    −b log 2 · (c+ρ+1/2+log₂ e) + o(b).

For h≥c_n+ε the expected exact-size count tends to zero. For h≤c_n−ε the independent witness mean grows at least exp(Ω(b)), and missing all of them has probability at most exp(−exp(Ω(b))). This beats the polynomial loss of conditioning on total n. Applying those two estimates at the adjacent integer thresholds proves the window.
