# The switch-share correction remains negative in a steep-weight range

In the Gaussian tangent model let n=k+1/2, λ=p/n, and t_n(p) be the fraction of the current switch atom needed to cancel the open weighted curvature tail there. Compare with the [cell-scale limit](https://github.com/eliottcassidy2000/math/blob/9aedafeca87ad6577ddba837007dd3c8afa0364d/research/weil-gilbreath-switch-atom-growing-weight-law.md) T(λ)=1/λ−1/(exp(λ)−1). For every fixed ε>0, uniformly for λ≥(1+ε)log n as n tends to infinity,

    t_n(p) − T(λ) = −(1+3η)/(2nλ) (1+o(1)),

where η=sΔ'''(s)/(3Δ''(s))≈1.422599 in the Gaussian lane. In particular it is strictly negative. This extends the sign to a superlinear range; it does not prove uniformity down to λ=0 or across the whole intermediate range.

## Single-switch comparison

Measure x in cell units to the right of the actual switch and write d=D_*/s=n+C/n+O(n^−3). Normalize the smooth decline by the current atom's mass and write its density as b_n(x). Write W(x)=(1+x/d)^−p. The exact normalized open-tail balance is

    t_n(p) = ∫_0^∞ b_n(x) W(x) dx − Σ_(j≥1) a_(j,n) W(x_(j,n)).

Near x=0 the active count is k+1=n+1/2. The [local switch-frame expansion](https://github.com/eliottcassidy2000/math/blob/9aedafeca87ad6577ddba837007dd3c8afa0364d/research/weil-gilbreath-switch-atom-growing-weight-law.md) gives b_n(0+)=1−(1+3η)/(2n)+O(n^−2). Before the next switch, the derivative of b_n is O(1/n), uniformly: the mean lane coordinate changes at speed O(1/n) and Δ is smooth near s. The next switch lies at x_1=1+O(n^−2). Replacing b_n by b_n(0+) on [0,x_1] costs at most O(1/n) times ∫_0^∞ x W(x) dx = O(1/(nλ²)). Extending the constant approximation past x_1 adds only the exponentially small weighted continuation.

For a detailed tail bound, smooth density and later atom masses in this normalization are uniformly bounded, and consecutive switch distances are ≥1−O(n^−2). The atom sum is bounded by a constant times W(x_1)+∫_(x_1)^∞ W(x) dx. The same tail integral controls the omitted smooth density. Since log(1+x_1/d)=(1+O(1/n))/n, the combined remainder is O(exp(−(1−O(1/n))λ)(1+1/λ)). This is o(1/(nλ)) uniformly for λ≥(1+ε)log n. The integral of W on the entire half-line is d/(p−1)=1/λ+O(1/(nλ²)+1/(n²λ)). Hence

    t_n(p) = 1/λ − (1+3η)/(2nλ) + O(1/(nλ²)+1/(n²λ)) + o(1/(nλ)).

The discarded term 1/(exp(λ)−1) in T(λ) is itself o(1/(nλ)) on the same range. The sign follows. This is a Gaussian-model result, not a transfer to the prime tape.
