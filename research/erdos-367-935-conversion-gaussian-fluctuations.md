# Exact Gaussian fluctuation scale for the growing-window powerful conversion

Let R_k(n)=B₂(∏_(0≤i<k)(n+i))/∏_(0≤i<k)B₂(n+i). Define μ_k to be the **exact** mean of log R_k over its joint residue period. If k→∞ and k=N^{o(1)}, then for n uniform in [N,2N) the variable
```
(log R_k(n) − μ_k) / sqrt(k log k)
```
converges in law to a centered Gaussian of variance
```
κ = 9 log 2 − 4 − log(2π) = 0.4004475586…
```
The same limit holds under uniform joint phase. This sharpens the [mean and concentration result](https://github.com/eliottcassidy2000/math/blob/5f50122c57714f6f8bdff18df383098c9e8a2d1c/research/riemann-erdos-growing-window-powerful-seam-typical-and-uniform.md), and covers widths well past the range where the entire phase modulus fits inside the observed interval. This is a limit for the conversion factor, not a bound on the individual powerful parts.

## Single-prime variance

At p<k write C for the count of multiples of p and B for the count of multiples of p². The exponent is E=(C−B)1_(C≥2). In the phase model p has an independent uniform residue mod p². In all cases the range of E has bounded diameter, since C and B are floor-or-ceiling counts and the truncation modifies C−B by at most one.

Replace E by F=C·1_(C≥2) at p>sqrt(k). There B is 0 or 1 and has expectation k/p². The difference of variances is O(k/p²): subtract the two means in the covariance formula, noting both centered variables have uniformly bounded sup norm and their difference before centering has expectation of its absolute value at most k/p². The variance below sqrt(k) is O(sqrt(k) log²k) even after log weights. Summing the replacement error above sqrt(k) costs O(sqrt(k) log²k) as well.

For sqrt(k)<p≤k/2 the approximant F=C; its variance is v(k/p) where v(u)={u}(1−{u}). For k/2<p<k the two possible values are 0 and 2, with the second probability k/p−1, so the variance is 4v(k/p). Thus the prime number theorem and a Riemann sum on every fixed interval in p/k away from zero give
```
Var(log R_k)/(k log k) → ∫_0^1 v(1/t) dt + 3∫_(1/2)^1 v(1/t) dt.
```
The omitted interval t≤δ contributes O(δ) in the limit, using the Chebyshev bound and the uniform bound on v. Prime logarithms may be replaced by log k in the normalized Riemann sum away from zero. A prime equal to k/2 changes nothing.

Change variables u=1/t. The integral of v(u)/u² from m to m+1 is (2m+1)log(1+1/m)−2. The sum from m=1 to M is (2M+1)log(M+1)−2log(M!)−2M, tending to 2−log(2π) by Stirling's formula. The extra term is three times 3log 2−2. This yields κ.

## Transfer the fluctuation, not the full CRT bank

On the independent phase model every summand centered at its exact mean is bounded by O(log k), negligible against sqrt(k log k). The bounded independent-array CLT applies. Moment convergence also follows directly by expanding powers of the sum: singleton indices vanish, and terms with a repeated index of multiplicity at least 3 are smaller than the pairing terms by a power of max|summand|/sqrt(Var). For an explicit bound on such a product use |E X_p^j| ≤ ||X_p||∞^(j−2) E X_p² for j≥2, and sum over indices. The positive variance asymptotic therefore gives exactly the Gaussian moments.

For any fixed moment order r, the expansion uses at most r distinct prime addresses per term. Each such term has period dividing the product of those primes squared, at most k^(2r). A uniform integer on [N,2N) has law mod that product within O(k^(2r)/N) in total variation. With at most k^r terms of magnitude O_r((log k)^r), the difference of raw moments centered at μ_k is O_r(k^(3r)(log k)^r/N). After normalization this tends to zero for k=N^{o(1)}. The Gaussian is moment-determinate, so the empirical law follows. This comparison never asks the full phase bank of size exp(2k+o(k)) to fit in the interval.

Do not center the Gaussian at an asymptotic μ_k+o(k): that error need not be smaller than sqrt(k log k). The exact local two-count mean is computable per prime. For example, write c=floor(k/p), b=floor(k/p²), r=k mod p, s=k mod p² and let J=floor(s/p)r+min(r,s). Of the p² residues, J have both counts attain their upper value, pr−J have only C upper, s−J have only B upper, and p²−pr−s+J have neither. This gives exact probabilities for E and a short independent replay. It gives normalized variances 0.35289, 0.36915, 0.37215, 0.37547 at k=128,1024,4096,16384 respectively, not a basis to extrapolate without the integral.

The [marked context distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/8739ac2bec5d8bf483d56575e5a56920de5cdd6a/abstract-concepts/erdos-367-935-exact-local-powerful-block-conversion.md) is here between retaining every phase and retaining only the addresses needed by a bounded-degree test. The unrestricted fixed-window upper questions in #367 and #935 remain separate.
