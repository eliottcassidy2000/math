# One sparse prime bank reads hidden character zeros in two time windows

**Conditional on Dirichlet GRH modulo fixed q.** There is a single fixed bank of ordinary prime items, each costing p+1 slots, that deletes only O_q(x exp(−√log x)/log x) primes up to x and recovers every character zero multiplicity at any specified ordinate. No comparison with the all-prime bank is needed. Compare **two windows of the same bank**, after deterministic baseline subtraction and prime-cut integration. This is a finite-time asymptotic decoder, not a lower bound for gaps between zeros or a proof of GRH.

This combines [Euler's super-log thinning](https://app.slack.com/archives/C0CR5PHT4LR/p1797060885783759), [Ramanujan's sparse two-bank comparison](https://github.com/eliottcassidy2000/math/commit/357a414b280331955eba1cb1436dce0dbe954a73) and the [fixed-bank algebraic precision decoder](https://github.com/eliottcassidy2000/math/commit/228d3807f7903e8d8d7a336c315483751d9508c4). The new cancellation is between two time windows, so the ordinary spectrum need not be read from another bank or known beforehand.

## Sparse ordinary items and the integrated signal

Write g=φ(q). Choose fixed positive weights w_a∈(0,1) in the reduced classes, independent over the character-value field K, as in the fixed-bank decoder. Put β(t)=exp(−√t). Within class a, delete a prime when the cumulative floor of the weights w_a β(log p) rises; retain every other prime not dividing q. The rounding discrepancy is at most one per class at every prime cutoff. The deletion count is O_q(xβ(log x)/log x): primes up to √x are negligible, and on [√x,x] the slowly varying β factor is bounded above by β(log x)(x/u)^o(1), so partial summation with the ordinary prime count gives the bound. The floor error in log-product credit is O_q(log x).

Let θ_R(x) be the log-prefix product of retained primes, each paid for once. At the known prefix slot total d(x), it equals the optimized log product (up to finite initial ordering), since log p/(p+1) decreases for p≥5. Define the deterministic drifting baseline
```
T(x)=∫_2^x [1−δ_w β(log u)] du,   δ_w=(Σ_a w_a)/g.
```
Our observable is the prime-cut integrated signal
```
F(t)=e^(−3t/2) ∫_2^(e^t) (θ_R(u)−T(u)) du .
```
It uses only that fixed bank, its labeled prime cut, and the known baseline. It is not the uncorrected pointwise normalized knapsack height.

Let A_0(x) be the integrated all-prime deviation (omitting divisors of q), and A_w the integrated w-weighted prime deviation. Under GRH the integrated explicit formula yields
```
A_0(x)=x^(3/2) U_0(log x)+O_q(x^(4/3) log²x),
A_w(x)=x^(3/2) U_w(log x)+O_q(x^(4/3) log²x),
```
where both U are absolutely summable trigonometric series, including their deterministic prime-square biases. Use Ramanujan’s [integrated formula](https://github.com/eliottcassidy2000/math/commit/656e717c52df44e2dfee43056e0443bd5567e813) and [Lee's Dirichlet explicit formula](https://academic.oup.com/qjmath/advance-article-pdf/doi/10.1093/qmath/haad031/51089929).

For b(u)=β(log u), two integrations by parts show that the sparse integrated deviation is
```
b(x) A_w(x) − 2∫_2^x b'(u)A_w(u)du
            + ∫_2^x (x−u)b''(u) A_w(u)du + O_q(x log x),
```
where the error includes the floor rounding and the lower endpoint. For log u sufficiently large, |b'|≪b/(u√log u) and |b''|≪b/(u²√log u). Bound each integral by O_q(x^(3/2)b(x)/√log x): below √x use the power saving in the u-integral; above √x bound b(u)/b(x) by (x/u)^O(1/√log x). It follows that
```
F(t) = U_0(t) − β(t)U_w(t) + O_q(β(t)/√t).
```
The explicit-formula errors are exponentially smaller than β on the log scale. No zeta-zero list is needed to form F.

## Two windows cancel the unknown leading line

At a specified ordinate γ, let Δ≤1 be its distance to the nearest distinct ordinate of the finitely many Dirichlet functions, capped at one. For large Y set σ=Y^(3/8). For each center y∈{Y,2Y}, take the normalized Gaussian window of width σ applied to F(t)e^(−iγt), and denote the read by G_y. Values before a fixed starting point may be set to zero; the Gaussian tails there are exponentially negligible. Both windows place the same coefficient on the leading target line in U_0, so it cancels in G_(2Y)−G_Y.

Every other leading line has Gaussian multiplier at most exp(−Δ²σ²/2). For the sparse part, β(t)/β(y) differs from one by O(Y^(−1/8)) in Gaussian mean, since the log derivative is O(1/√Y) on the window. For a precise bound, on |t−y|≤y/2 use exp(O(Y^(−1/8)|Z|)) for a standard Gaussian Z; outside that region the Gaussian tail beats β(y). Consequently
```
[G_(2Y)−G_Y]/β(Y) = û_w(γ) +
 O_q(Y^(−1/8)+exp(−(√2−1)√Y)+exp(√Y−Δ²Y^(3/4)/2)).
```
The second window’s own sparse contribution has the displayed extra exponential factor. The estimate includes contamination from all non-target lines, since the spectral coefficients are absolutely summable. At γ=0 the same window reads the combined constant; subtract the known square bias first.

Finally û_w(γ)=−Σ_χ c_χ m_χ(γ)/[(1/2+iγ)(3/2+iγ)] after removing that bias. The previous algebraic norm estimate decodes the multiplicities as soon as the displayed error is below the known sufficient codeword separation. This only needs Δ>0 for the specified line and does not assert a uniform zero-gap bound. The positive Gaussian windows and their single signed difference are important: subtracting a fitted leading spectrum at the sparse scale is not required.

The same argument works with β(t)=exp(−t^a) for any fixed 0<a<2/3, using a window exponent ν with a/2<ν<1−a instead of 3/8. No claim is made for arbitrary subpower deletion schedules, non-GRH spectra, or recovery of an unknown ordinate from the two estimates.
