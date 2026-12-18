# The critical twin rectangle can discard more bad shifts

The [localized far-edge sieve](https://github.com/eliottcassidy2000/math/blob/c216cf25a4173ae21564b9b3680e32b0b4a61692/research/littlewood-narcissistic-carry-pell-hardy-littlewood.md) priced an exceptional shift by the largest possible singular series at height X. The [exact overlap-mass theorem on initial intervals](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-littlewood-shift-exceptional-mass-exact-overlap-constant.md) suggests a smaller price for a whole discarded set. Here its leading local constant survives in a moving critical-width band, and a second, geometric discount applies at both tips. Together these weaken the required forecast on **actual** four-prime counts. They do not prove it.

Write t=log X and Y=X/t. Use the [critical rectangle](https://github.com/eliottcassidy2000/math/blob/ff292b69be505e33ceadee7d8a51aa6da878976a/research/hardy-littlewood-far-edge-reciprocal-envelope-logarithmic-band.md) with 2<=n<=P and Q<n+h<=X, both horizontal windows of length comparable to Y. Denote by A(h) the actual count where n,n+2,n+h,n+h+2 are prime, by l(h) the real section length, and by S(h) its four-form singular series. The weight W(h) is the section integral of 1/(log²n log²(n+h)), with both logs kept as in the [exact local calibration](https://github.com/eliottcassidy2000/math/blob/d80edf3f9fc4cb2ceba66c6c2b497d7d2cded49a/research/littlewood-hardy-littlewood-far-edge-polylogarithmic-series-error.md).

**Sufficient forecast, with two omissions.** Fix c>0. It suffices to establish the old pointwise estimate
```
A(h) − S(h) W(h) = O(Y/t^(5+c))
```
on admissible shifts outside (i) an arbitrary exceptional set of size o(Y/[t(log log t)²]), and (ii) both end strips of width L=o(Y/sqrt(t)). The strips can be discarded in their entirety, independently of the number of exceptional shifts in the middle. Relative to the earlier uniform exceptional-set price, the squared loss falls from (log t)² to (log log t)²; with t=log X these are the square of the double log and the square of the triple log, respectively.

## The sharp local price of a sparse set in a moving band

Let J⊂[3,X] be any integer interval of cardinality comparable to Y, and R a positive integer with u=log(|J|/R)→∞ and u<=sqrt(t). Then uniformly over such moving J and R,
```
max_{E ⊂ J, |E|=R} Σ_(h∈E) S(h)
    = (1+o(1)) s₂ e^(2γ) R (log u)²,       s₂=2C₂.
```
This equality is for the model weights, not the prime count. Here is a positive CRT moment proof with a uniform moving-interval error.

Only h≡0 mod 6 contribute. On that class write S=K∏_(p>=5)(1+c_p/(p−4)), with K=(27/2)∏_(p>=5)(1−4/p)(1−1/p)^(-4), and c_p(h)=2 on h≡0, 1 on h≡±2, and 0 otherwise. For m=ceil(u log(2+u)), expand S^m, retaining at each p the three possible nonconstant residue pieces. The sum of their coefficients β_p satisfies
```
β_p <= 3[(1+2/(p−4))^m−1].
```
All active primes divide h(h−2)(h+2), so terms at actual h have squarefree modulus at most (X+2)^3. Count each specified CRT class in the moving interval by |J|/(6d)+O(1). The sum of rounding errors divided by |J| is at most
```
K^m / |J| · product_(5<=p<=X+2)(1+β_p) = X^(−1+o(1)).
```
Indeed the log product for p<=m is O(m+m log log(2m)) by the maximal factors and [Mertens' product theorem](https://arxiv.org/abs/1809.04888); for p>m each β_p=O(m/p), apart from immaterial bounded initial m. This gives O(m log log X)=o(t). Positivity lets the density main term be upper-bounded by restoring the unrestricted Euler product. Through p<=m use the local maxima M_p=1+2/(p−4). Beyond m the mean factor is 1+β_p/p and their product is exp(O(m∑_(p>m)1/p²))=exp(O(1)), sufficient even without a prime tail asymptotic. Taking the mth root gives
```
(|J|^(-1) Σ_J S(h)^m)^(1/m) <= (1+o(1)) K product_(5<=p<=m) M_p.
```
The constant is unaffected by the 1/6 admissibility probability when taking large roots. Hölder costs exp(u/m)=1+o(1). Finally K∏_(5<=p<=m)M_p∼s₂ e^(2γ)(log m)²: combine (1−4/p)M_p=1−2/p with the usual twin Euler product, and include the factors at 2 and 3. Since log m∼log u, this is the desired upper bound.

For the lower bound choose z=u/4 and h divisible by the primorial through z. By the prime number theorem the modulus is exp((1+o(1))z), so every such J contains more than R multiples. At those h all the small primes attain their maxima. The generic factors beyond z have a positive product 1+O(1/z), so they do not erase the lower bound. This transfers the constant from initial intervals to moving bands; simply applying the initial-interval theorem with ambient X would lose the width information. It analyzes moments of one *fixed* tuple pattern in a moving interval, unlike [Kuperberg's many-offset moments](https://arxiv.org/abs/2210.09775).

## Transfer to real counts and the skinny tips

The [local upper-sieve argument](https://github.com/eliottcassidy2000/math/blob/c216cf25a4173ae21564b9b3680e32b0b4a61692/research/littlewood-narcissistic-carry-pell-hardy-littlewood.md) actually gives, on each admissible section,
```
A(h) ≪ S(h) [l(h)+Y^(1/2)]/t⁴.
```
For this run the same dimension-four combinatorial sieve with length parameter U=max(l(h),Y^(1/2)): take D=U^(1/2), z=D^(1/s) with fixed sufficiently large s. The remainder from counting CRT classes is O(D log³D), and small prime values contribute O(z). Both are absorbed by U/t⁴; log U is comparable to t. This controls a section using its own length even when h is close to X. W(h) obeys the same upper bound without S: split at n=Y^(1/4), bounding that piece by O(Y^(1/4)/t²) and using log n≍t on the rest. Inadmissible shifts contribute only O(Y) to actual counts as before.

For an arbitrary bad set inside the band, pad it if necessary up to R in a range where u∼log t and R=o(Y/[t(log log t)²]); this is always possible by taking at least Y/t² extra places. The sharp mass theorem thus yields Σ_bad S(h)=o(Y/t). Multiplying by Y/t⁴ controls both true and predicted discarded weights by o(Y²/t⁵). For an end strip, l(h)<=L+O(1) and the [uniform singular-series mean](https://github.com/eliottcassidy2000/math/blob/d80edf3f9fc4cb2ceba66c6c2b497d7d2cded49a/research/littlewood-hardy-littlewood-far-edge-polylogarithmic-series-error.md) gives Σ_strip S(h)=O(L+log⁴X). Its cost is O((L+Y^(1/2)+1)(L+log⁴X)/t⁴)=o(Y²/t⁵). The good-shift errors contribute O(Y²/t^(5+c)). These are exactly the error allowances of the critical rectangle; its reciprocal-envelope argument would then give the Hardy–Littlewood twin asymptotic.

The new conclusions are an unconditional upper bound on the true mass of the discarded strips/shifts, and a sharp leading constant for their model weights. The arithmetic asymptotic for the retained shifts remains open.
