# The critical inverse-density moment has an exact logarithmic coefficient

The [small-value scaling law](https://github.com/eliottcassidy2000/math/blob/404eb96e8178e17c6c9311c3c70e1f451ccc9138/research/gilbreath-cap-three-density-small-value-exponent.md) makes the inverse-moment threshold quantitative. Let R be the synthetic cap-three density under ν, μ=Rν, and α=log₂(3/2). Set

    A = ∫_(1/2 < R ≤ 1) R^(−α) dν.

For each integer n≥0, one has the exact identity

    ∫_(2^(−n)<R≤1) R^(−α) dν = n A.

Every dyadic shell contributes the same amount: dilation by 1/2 multiplies its probability measure by 2/3, while the critical weight multiplies by 2^α=3/2. Since the law has no atoms, the shell convention does not affect the equality. For arbitrary ε down to zero this gives

    ∫_(R>ε) R^(−α) dν = A log₂(1/ε) + O(1).

The bounded remainder after subtracting the logarithm is exactly periodic in log₂ ε for ε≤1, up to the constant tail above 1. Under μ the same coefficient applies at the reciprocal threshold 1+α, since the extra R in dμ cancels that additional inverse power.

There is also an exact Mellin denominator below the cutoff. For real s<α,

    ∫_(R≤1) R^(−s) dν
      = [∫_(1/2<R≤1) R^(−s) dν] / [1−(2/3)2^s].

The numerator is entire as a function of complex s (R is bounded away from zero and infinity on this shell). Thus the truncated moment has a meromorphic continuation with possible simple poles on α+2πiZ/log 2, and the real critical pole is genuine with asymptotic A/[(α−s)log 2] as s increases to α. Some nonreal poles may cancel; the exact oscillation cannot be replaced by a constant lower-tail density.

All statements concern the synthetic address law, not prime-derived gaps.
