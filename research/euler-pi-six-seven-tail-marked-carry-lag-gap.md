# A decimal carry reduction and uniform gap tests for the {6,7}-tail question

The question is whether infinitely many digits of pi are outside {6,7}; it is much weaker than normality. The calculations here give necessary conditions on the opposite hypothesis, not a proof of the claim.

Let C consist of all sums Σ ε_j 10^-j with ε_j∈{0,1}; then an eventual {6,7} tail is exactly {10^n pi}∈2/3+C for all sufficiently large n. Multiplying the tail by 9 is a carry-free change of coordinates:
    
    9 (2/3 + Σ ε_j 10^-j) = 6 + Σ (9 ε_j) 10^-j.
    
Thus eventual {6,7} for pi implies eventual {0,9} for 9pi. Conversely, eventual {0,9} for 9pi is not alone enough: one must keep the integer part of 9{10^n pi} equal to 6, not another value in 0..8. The mark eventually stabilizes for a {0,9} tail because consecutive zero/nine digits of its fractional coordinate change that integer part by −r or 9−r modulo 9, making its residue mod 9 invariant while the digits are 0 or 9. More directly, if 9·10^n pi=M+f with f∈[0,1) and all later digits 0/9, then each later floor is 10M+0 or 10M+9, so M modulo 9 remains fixed. The anchored converse requires exactly M≡6 mod 9. This is the arithmetic meaning of keeping the named carry.

## Exact lag-gap fence

Put X_n={10^n pi}. If the two-digit hypothesis holds from N onward, then for every n,m≥N the absolute difference |X_n−X_m| is either zero or belongs to
```
union over j≥1 of [ (8/9)10^−j, (10/9)10^−j ].
```
Indeed the first differing digit at position j contributes ±10^−j, and the entire remainder has absolute value at most 10^−j/9. Conversely the two endpoints of each annulus are attained by a suitable pair of abstract binary tails, so this cannot be strengthened just by moving the interval endpoints. For pi the zero case is impossible at distinct n,m by irrationality. The absolute difference is <1/2, hence equals the distance of (10^m−10^n)pi to the nearest integer. Thus to refute the hypothesis, it suffices to show infinitely many arbitrarily late pairwise lag tests land in any intervening gap, e.g. (1/90,4/45). This target is much weaker than uniform distribution of the decimal shift orbit.

It also gives a finite-range recurrence bound from the irrationality measure. If two tails at n and n+h agree in their first K digits, then ||(10^h−1)10^n pi||≤10^−K/9 under the two-digit hypothesis. For any μ>7.103205334137..., [Zeilberger–Zudilin](https://arxiv.org/abs/1912.06345) gives a constant c_μ>0 such that rational approximations satisfy |pi−p/q|≥c_μ q^−μ. Taking q=10^n(10^h−1) and a nearest integer numerator (reduction only improves the lower bound) shows K≤(μ−1)log₁₀ q+O_μ(1). This controls extreme coincidences, not an aperiodic tail.

There is also a clean block-energy witness. For every lag and every sufficiently late n,
    
    Re exp(2πi (10^(n+h)−10^n) pi) ≥ cos(2π/9)>0.76.
    
Therefore a deterministic upper bound below that threshold on a sufficiently late average of this lag statistic would refute the tail. [Meng's adaptive block-energy paper](https://hexagonmath.org/pdf/2612.02727) suggests aggregate testing across lags; its Gaussian and mixing hypotheses do not apply to pi. [Sadahiro's ordered interval-shift paper](https://hexagonmath.org/pdf/2612.02626v1) suggests retaining endpoint shifts exactly; here first-difference carry already makes endpoints exact, without its quadratic-minimum hypotheses. The original supplied URL numbers resolve via aiXiv indexing to these source PDFs, rather than being the PDFs' native numbers.

A critical obstruction to a purely formal proof: [Bugeaud's Thue–Morse–Mahler theorem](https://www.numdam.org/articles/10.5802/aif.2666/) supplies a two-symbol decimal sequence t_j with irrationality exponent exactly 2. Rational translation by 2/3 changes its {0,1} digits to {6,7} (a finite index shift or rational adjustment absorbs the starting convention), without changing the exponent. Thus even strengthening pi's irrationality exponent bound all the way to 2 would not by itself eliminate this tail. A promising proof would have to use a pi-specific bound for the lacunary phases above, or pi-specific rational approximants with controlled denominators and marked tails.

Archive roles: the [998001 complement carry lift](https://github.com/eliottcassidy2000/math/commit/06decbb056fc2cff265ba0a9caa1ac9efd5671c1) suggests an exact carry-free coordinate change; the [fixed-lag Fourier sieve](https://github.com/eliottcassidy2000/math/commit/fabf9f09e215470271e66cfb04e4d5da833d666e) keeps actual lag phases rather than counts; the [signed odd-table false-join bounds](https://github.com/eliottcassidy2000/math/commit/b12a90ab7806d1e2d9141a5035d05c3af1571640) emphasize separating the shared address from a coincidental readout. No claim of a new digit of pi is inferred from the finite geometry.
