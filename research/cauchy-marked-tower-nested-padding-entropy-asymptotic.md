# Nested tower padding favors the binary start at stretched-exponential scale

Answer the nested-bank sampling question from the [exact binary/ternary census](https://github.com/eliottcassidy2000/math/blob/e15fb9173ac8de3ac82a03d46f7ab2436fd574a7/research/hardy-marked-tower-one-tag-height-gaps-and-census.md). Count *unlabeled multisets of arity types*, not labeled partitions. Let p₂(n) and p₃(n) be the padding coefficients of the two [Euler products](https://github.com/eliottcassidy2000/math/blob/7a3772e55daf97e3cb3f819d4b100b3befcede83/research/cauchy-marked-permutation-tower-one-tag-height-spectrum.md#full-count-in-the-entire-first-dyadic-interval). Both satisfy

    log p_j(n) ∼ C n^θ,
    ρ>1 solves ζ(ρ)=2, θ=ρ/(ρ+1),
    K=Γ(ρ) ζ(ρ+1)/[−ζ′(ρ)], C=(ρ+1)(K/ρ^ρ)^(1/(ρ+1)).

For L/2^h→λ with 3/2<λ<2, their budgets are asymptotic to (λ−1)2^h and (λ−3/2)2^h respectively. Consequently the log of the binary-to-ternary count ratio is asymptotic to

    C 2^(hθ) [(λ−1)^θ − (λ−3/2)^θ].

Thus among such nested height-h banks the ternary start is stretched-exponentially rare, even though it is fully admissible throughout that interval.

## Real-axis coefficient proof

Let A(w) count ordered arity lists with product w. [Hwang's paper on the Kalmár summatory theorem](https://www.sciencedirect.com/science/article/pii/S0022314X99924678) gives Σ_(w≤x) A(w)∼ x^ρ/(−ρ ζ′(ρ)). The two allowed-color multiplicities differ from A(w) only by deleting the singleton and at most one color on each weight of a geometric progression, so their summatory counts have the same asymptotic. Partial summation gives Σ a_j(w)e^(−tw)∼ Γ(ρ)t^(−ρ)/(−ζ′(ρ)). Summing over repetition orders in log P_j(e^(−t)) then gives K t^(−ρ); domination follows from the summatory O(x^ρ) bound and the convergent series Σ l^(−1−ρ). The same partial summation with w and w² gives the tilted total-size mean ∼ρK t^(−ρ−1) and variance ∼ρ(ρ+1)K t^(−ρ−2). For the sums with w and w² one applies the same bounds to the two differentiated series, whose outer factors are respectively 1 and l, again giving a convergent Σ l^(−1−ρ).

The upper bound for the individual coefficient follows from p_j(n)≤P_j(e^(−t))e^(tn), with t=(ρK/n)^(1/(ρ+1)). For the lower bound, choose t instead so that ρKt^(−ρ−1)=(1−ε)n for fixed 0<ε<1/4. Under the independent geometric multiplicity law at this t, the size lies in [(1−2ε)n,(1−ε/2)n] with probability tending to one: the relative variance is O(t^ρ). Some fixed integer k in this interval then has tilted probability at least (1−o(1))/(n+1). Hence its coefficient has log at least log P_j(e^(−t))+tk−O(log n).

Both Euler products allow fixed colors of weights 4 and 5: the one-entry types (4) and (5) are permitted even when the pure binary list of weight 4 is removed. Every integer ≥12 is a nonnegative combination of 4 and 5. Pad from k to n using a fixed combination with those two colors; for that one k the operation is injective. Thus p_j(n)≥p_j(k), which transfers the tilted lower bound to the individual coefficient without any complex-axis saddle estimate. Taking ε→0 yields the stated C, the same value as the upper bound. Only the leading logarithm is claimed, not a relative asymptotic for the counts.
