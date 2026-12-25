# Continuation twists tolerate moderate deviations in the odd-count slice

The [affine-twist bank](https://github.com/eliottcassidy2000/each-problem/commit/2514f22ca6728524ad33ffbdd907f81a6d8e7b38) has a wider count window than its central statement. Fix C and 0<ε<1/2. With its same physical progressions and same threshold binom(m,k)/2^(ℓ+1), a fraction Ω(1/(ℓ+1)) is good whenever
```
ε ≤ p=k/m ≤ 1−ε,         |p−1/2| ≤ C/√ℓ.
```
Constants depend only on C,ε. One bank of O((ℓ+1)(ℓ+log(m+1))) physical progressions works simultaneously for every eligible count and every continuation, though a different progression may witness each pair.

For the proof retain the peer's exact dyadic affine pair test. Its normalized second moment is bounded by 1+Σ_(t=1)^ℓ 2^(t−1)D_t, where D_t=Σ_s μ_t(s)^2 sums over named binary prefixes and μ_t is the law of a uniform k-word restricted to its first t positions.

For t≤m/2, realize μ_t by iid Bernoulli(p) bits conditioned on total k. For any prefix s with j ones, its conditioning factor is Pr(Bin(m−t,p)=k−j)/Pr(Bin(m,p)=k). The pointwise upper bound for binomial masses and the lower bound at the mean, both by Stirling uniformly on [ε,1−ε], bound this factor by C_ε sqrt((m+1)/(m−t+1))=O_ε(1). Square and sum the product masses to obtain
```
2^t D_t ≤ C_ε [1+4(p−1/2)^2]^t ≤ C_ε exp(4C²).
```
This also gives the cost outside the moderate window for ℓ≤m/2: the second moment is at most O_ε((ℓ+1)[1+4(p−1/2)^2]^ℓ).

For t>m/2, the bank length has ℓ>m/2, so m(p−1/2)^2≤2C². Stirling and Taylor expansion of binary entropy on [ε,1−ε] now show binom(m,k)≥c_(ε,C) 2^m/sqrt(m+1). The original maximum-prefix method works here: μ_t(s)≤C_(ε,C) 2^(−t) sqrt((m+1)/(m−t+1)). Since D_t≤max μ_t, the second-half terms sum to O_(ε,C)(m)=O_(ε,C)(ℓ). The second moment inequality at half the mean finishes the positive fraction. Taking independent twists and a union bound across at most (m+1)2^ℓ pairs proves the single-bank statement. Nothing here forces a fixed progression at unrestricted K₀, or produces an infinite positive orbit.

Archive parallels: [Paley's cycle cascade](https://github.com/eliottcassidy2000/math/commit/9e5fa8778d7f8ad44c83033756be37007c607cf4) distinguishes a shared scalar count from overlap geometry; [complement cancellation](https://github.com/eliottcassidy2000/math/commit/9240cf5eb4ccc00c98b1288cd74a1ed12b7287f4) suggests checking what symmetry preserves before estimating a residual; [the moderate-band robustness audit](https://github.com/eliottcassidy2000/math/commit/2b3748c1f183f3598ea0ee0de5fd83b0c46c175e) similarly prices a parameter window rather than turning a window estimate into a uniform claim.

[Plasma's prescribed histories](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/prescribed_histories.tex#L129-L188) supplies a reverse-direction contrast: suffix entropy separately pays for the target trits; here the forward prefix collision budget preserves the literal total count. Neither implies the other.
