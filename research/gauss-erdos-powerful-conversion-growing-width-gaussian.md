# A Gaussian window law for the exact 367/935 conversion factor

The [finite CRT conversion](./erdos-powerful-block-growing-width-sharp-conversion.md) gives the worst start at each width. Its typical fluctuation for growing width also has a sharp limit. Let R_k(n) be the block powerful part divided by the product of the k individual powerful parts, and pick n uniformly modulo W_k=∏_{p<k}p². Write μ_k=E log R_k. Then

    (log R_k−μ_k) / √(C k log k)  converges in law to N(0,1),

where with r(x) the fractional part of 1/x,

    C = ∫_0^(1/2) r(x)(1−r(x)) dx + 4∫_(1/2)^1 r(x)(1−r(x)) dx > 0.

This also holds for n uniform in any interval of H_k consecutive integers whenever H_k/W_k→∞. In particular the critical width k≈α log X/log log X from the worst-factor calculation is covered on [X,2X]: W_k=exp(O(k))=X^o(1). This is only the finite overlap statistic, not a distribution theorem for the hard individual powerful parts.

Proof. The independent CRT exponents E_p in R_k count valuation-one positions, except that they give zero when the window has only one multiple of p. The number M of multiples is floor(k/p) plus a Bernoulli bit of mean frac(k/p). The number of multiples of p² also has a two-point range. Thus E_p has range length at most two, uniformly: for p≤k/2 subtract the two counts, and for p>k/2 a lone multiple contributes zero while a pair contributes at most two.

Fix ε>0 and take p≥εk. For large k the window contains no multiple of p² except with probability k/p²=O_ε(1/k). Removing this rare correction changes the variance by O_ε(1/k), since the ranges of both random variables are at most two. When p≤k/2 the simplified exponent equals M; when p>k/2 it equals 2·1[M=2]. The limiting variance divided by k log k on this prime range therefore tends, by the prime number theorem and a Riemann-sum approximation for the bounded piecewise continuous integrand, to the stated integrals truncated below ε. The total variance from p<εk is O(∑_{p<εk}(log p)²)=O(εk log k), so letting ε→0 gives Ck log k. Each centered logarithmic summand is bounded by 2log k. The ratio of that bound to the total standard deviation tends to zero, giving Lindeberg and the Gaussian limit. Finally any interval of length H_k consists of full residue laps and at most one residual lap; the empirical and uniform residue laws are within W_k/H_k in total variation. Use the same deterministic μ_k for both.

Archive transfers: the paired frequency clock distinguishes common prime addresses from independent ones; the marked tournament zero-face model warns not to retain the single-hit term on the large-prime half; the Hardy–Littlewood wheel calculations make explicit when a growing CRT bank is still read uniformly by one physical interval.

The variance constant simplifies to C=8 log 2−4−log π≈0.40045. Substitute u=1/x. The contribution from each u∈[j,j+1] is I_j=(2j+1)log(1+1/j)−2, with weight four for j=1 and one otherwise. The partial sums of I_j telescope to (2M+1)log(M+1)−2log(M!)−2M, which tends to 2−log(2π) by Stirling. Add 3I_1. This places π in the variance through Stirling's constant, not through the arithmetic prime count.