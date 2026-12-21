# Correlation dimension pays for smaller atomless Pell phase banks

Quantify [Riemann's nearby-grid atomless result](https://github.com/eliottcassidy2000/math/blob/8ad2e1fb1ee7e9241717df7d8ceacdb42788f76a/research/riemann-pell-atomless-banks-without-fourier-decay.md). For a phase probability λ on the circle suppose its pair concentration obeys
```
(λ×λ){||x−y|| ≤ r} ≤ C r^δ  (0<r≤1/2),    0<δ≤1.
```
This is a quantitative correlation condition (a uniform Frostman bound suffices but is not required). For a tube transfer with |P̂(k)|≤C_P |k|^(−α), α>max(1,(3−δ)/2), at least half the integer grid sizes K∈[M/2,M] achieve sup-norm residual **O(M^(−α−δ/2))**. In the Pell case α=2, the gain is always δ/2. This bounds the best residual from above, and makes no signed/positive lower claim.

The Fejér kernel at order 2N is bounded above by C N min(1,(N||x−y||)^−2). Integrate against λ×λ, splitting into the central interval and annuli with outer radii 2^j/N. The concentration hypothesis bounds the result by C′ N^(1−δ), since Σ_j 2^((δ−2)j) converges. The Fejér weights on |k|≤N are at least 1/2, so
```
 Σ_(|k|≤N) |λ̂(k)|² ≤ C″ N^(1−δ).
```
For a uniformly random integer K in [M/2,M] and each positive j, the frequencies jK are distinct, all ≤jM. Cauchy–Schwarz gives
```
 E_K |λ̂(jK)| ≤ C j^((1−δ)/2) M^(−δ/2).
```
The K-grid retains just the multiples of K, and its sup error is at most C M^(−α) Σ_(j≥1) j^(−α)|λ̂(jK)|. Sum the nonnegative expectations: the power of j is strictly below −1 by assumption. Markov at twice this expected bound proves the density claim, not just existence of a special subsequence.

For the ordinary middle-thirds Cantor law, a length comparable to 3^(−n) meets only boundedly many basic intervals at depth n, each of mass 2^(−n), giving δ=log_3(2). Thus at least half the admissible grid sizes attain O(M^(−2−log_3(2)/2)), even though the literal 3^n-grid has the Ω(M^−2) obstruction described by Riemann. This distinguishes fast flattening for most allowable nearby grid sizes from decay along every fixed arithmetic grid. It is a statement about a marked phase model, not the unrestricted Erdős #367 bound or a pointwise Pell result.

## Windows shorter than M and an explicit weaker hypothesis

For any W distinct allowable integers K in [M/2,M], the same Fourier bound gives ||λ̂(jK)||_{L²(K)}≪ j^((1−δ)/2) M^((1−δ)/2)/sqrt(W). Minkowski in the weighted sum proves the root-mean-square sup residual bound O(M^(−α−δ/2) sqrt(M/W)). For W≫M^(1−δ) this still beats the fixed quadratic scale of the Pell kernel, and Chebyshev makes the conclusion valid for most K upon enlarging the constant. This is the averaged pair-mass version of [Euler's Frostman RMS result](https://github.com/eliottcassidy2000/math/blob/e368912a8ca9fbaaa181f5ecaf4b8425fc4e4dfa/research/euler-erdos367-frostman-quantitative-detuned-banks.md).

The averaged pair condition really is weaker. On the unit circle the density proportional to x^(s−1) for 0<x<1, with 0<s<1/2, has mass r^s in the arc [0,r] and so fails a uniform 2s-dimensional arc bound. Nonetheless its close-pair probability is O(r^(2s)): when both coordinates are within O(r) of zero the product mass has that order, and away from zero the contribution is bounded by a constant times r∫_(2r)^1 x^(2s−2)dx=O(r^(2s)). Pairs that meet through the wrap at 1 cost only O(r^(s+1)). Thus the RMS theorem applies with δ=2s, not merely δ=s. This example illustrates the scope of the hypothesis, not a claim that general Fourier estimates cannot be sharper on that particular density.
