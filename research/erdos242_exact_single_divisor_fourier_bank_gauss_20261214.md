# Exact one-copy Fourier thinning reaches exponent 0.260668

Extend [Euler's phase-weighted bank](https://github.com/eliottcassidy2000/abstract-structures/commit/1ada6b878dbaa29d87f472f667c5220fc71d855c). Treat squares in the thinning window as exceptional, not as a reason to weaken the contraction at every local prime. Then separate the finite-order characters from the large-order bulk. The two changes give an unconditional density-one theorem on a wider bank.

**Theorem.** Let `β = 4/9 − √3/(3π) = 0.2606681459…`. Fix any `0<α<β` and any fixed reduced prime progression imposing `P≡1 mod 4`. For some `c=c(α)>0`, apart from a relative `O((log x)^(-c))` fraction of its primes `P≤x`, simultaneously for every `r≡3 mod 4, 3≤r≤(log x)^α`, the full unordered row count satisfies
```
F(P,r) = τ((PX)^2)/(2φ(r)) · (1+O((log x)^(-c))),
X=(P+r)/4.
```
No GRH, Dickson, or unproved prime-tuple assumption is used. This does not cover every input.

## Read the exact local contraction

Remove `P≤R=(log x)^α`; then `PX` is a unit modulo r. The normalized divisor Fourier coefficient at a character χ is the product, over `q^e||PX`, of the normalized centered sums over `[-e,e]`. For `e=1` its local absolute value is exactly
```
f(χ(q)),    f(e^(it))=|1+2 cos(t)|/3.
```
Every other local factor is ≤1. Put `L=log log x`, `y=exp((log x)^δ)`, `Z=x^(1/(200L))`, with fixed small δ>0. Remove every P for which for some inspected r and some prime `y<q≤Z`, `q²|X`. A count over all integers P bounds the relative excluded prime fraction by
```
O(R log x · (1/y + Z/x)),
```
which is smaller than any inverse power of log x. Indeed for each r,q it is one congruence modulo q², with at most x/q²+1 integers. Also remove `P≤Z` so the monitored q cannot equal P. On the remaining primes the full coefficient satisfies
```
|Fhat_r(χ)| ≤ ∏_(y<q≤Z) [1 − (1−f(χ(q)))·1_(q|X)].
```
The product on the right is nonnegative everywhere, so its average over all progression primes majorizes the coefficient contribution of the good primes. No squared modulus is required in the analytic sieve.

## Sieve and character order

Apply [Euler's weighted Bonferroni argument](https://github.com/eliottcassidy2000/abstract-structures/commit/1ada6b878dbaa29d87f472f667c5220fc71d855c) with weights 1−f and even degree `J=2⌈10L⌉`. In detail each chosen subset of q's is one reduced CRT progression of squarefree modulus ≤Z^J times the fixed progression modulus. It has reduction probability ∏1/(q−1) in the independent model. The coefficient of each modulus has absolute value ≤1. The prime-distribution error is negligible uniformly, by [Bombieri’s large sieve theorem](https://doi.org/10.1112/S0025579300005313) in its prime arithmetic-progression mean form. The gap between the independent product and its even upper truncation is bounded by `((1+o(1))L)^(J+1)/(J+1)!`, which is negligible here.

If χ has order m≥2, its values are equally distributed over the m-th roots on reduced residue classes. Let `A_m = (1/m)∑_(j=0)^(m−1) f(exp(2πij/m))`. By [Siegel–Walfisz](https://doi.org/10.1007/BF01218882) on `[y,Z]`, with r≤(log y)^(α/δ), partial summation gives
```
Σ_(y<q≤Z) (1−f(χ(q)))/(q−1) = ((1−δ)(1−A_m)+o(1))L,
```
uniformly in r,χ. Thus the expected absolute Fourier coefficient on the retained primes is `O((log x)^(-(1−δ)(1−A_m)+o(1)))`.

- Quadratic m=2 has `A_2=2/3`; for m≥3 the mean square of f is 1/3 by orthogonality, hence `A_m≤1/√3`. The loss for all nontrivial bounded orders is at least 1/3. For any fixed M, the number of characters of order ≤M across r≤R is `O_M(R(1+log R)^(M−1))`: for each order j≤M, the CRT decomposition into cyclic odd prime-power groups gives at most `j^ω(r)≤τ_M(r)`, and summing the M-fold divisor function gives the bound. Their aggregate error tends to zero by a log power since `α<β<1/3`, taking δ small.
- As m→∞, `A_m→a_∞=(1/(2π))∫ f(exp(it))dt = 1/9 + 2√3/(3π)`. The negative interval is `2π/3<t<4π/3`; integration there gives the extra term. Given `2α<1−a_∞`, choose fixed M large and δ small so `(1−δ)(1−A_m)>2α+ε` for m>M and some ε>0. There are O(R²) characters in this class. Their total expected absolute mass again decays by a power of log x.

Markov on the sum of both Fourier masses gives the uniform good set and log-power error. Fourier inversion at −1 and the free reciprocal pairing give the claimed row count. The same sum gives density-one equidistribution for all unit residue classes of the normalized divisor ratios simultaneously, if one wants that stronger read rather than just −1.

## Scope of the exponent

This proof treats the large-order modes by summing absolute first moments. It does not prove a sharp limit for that entire class of approaches, a larger bank at the endpoint, or any pointwise bound on the first successful row. The bounded-order census is structural: applying the worst quadratic loss across O(R²) characters would unnecessarily shrink the bank. The exact centered three-term factor also must not be asserted at higher valuations; the square-exception deletion is essential.
