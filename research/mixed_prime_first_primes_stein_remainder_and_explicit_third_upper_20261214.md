# A largest-prime error bar for the global Gaussian optimum

For the first n prime sheets let S=Σp, Q=Σp², P=max p, and M_n be the global minimum normalized trade cost of full denominator. The [existing quantitative bounds](https://github.com/eliottcassidy2000/math/blob/a483147e136150aeb4094b0cc2b1dcbecd5579ce/research/mixed_prime_global_gaussian_quantitative_remainder_20261214.md) can be sharpened:
```
S/2 + sqrt(Q/(2π)) − O(Q_small/sqrt(Q) + P²/sqrt(Q))
    ≤ M_n
    ≤ S/2 + sqrt(Q/(2π)) + (1+1/(2 sqrt(2))+o(1)) P ,
```
where Q_small is the squared-weight sum for p≤2 sqrt(S). The upper error is now O(n log n), compared with O(n^(4/3) log n) from smooth replacement. The coefficient 1+1/(2√2), using Ramanujan’s concurrent fixed-control relay, is an upper bound, not the exact third term. The lower side still loses the small-sheet variance. This concerns the finite sheet-trade model, not the actual asymptotic Erdős #600 graph gap.

## Normal comparison for an absolute-value read

Let X=Σ a_i ε_i for independent fair signs, σ²=Σ a_i² and A=max a_i. There is an explicit one-coordinate zero-bias coupling: choose i with probability a_i²/σ², and in X replace that summand by an independent uniform on [−a_i,a_i], obtaining X*. Conditional integration of f' on this interval gives E[X f(X)] = σ² E[f'(X*)]. For example the i-th term on the left conditioned on the other summands Y is (a_i/2)[f(Y+a_i)−f(Y−a_i)], which is a_i² times the conditional average derivative.

For h(x)=|x| and μ=√(2/π), use the standard normal Stein equation f'(x)−x f(x)=|x|−μ. Its explicit solution on x≥0 is
```
f(x)=−1+μ ∫_0^∞ exp(−xt−t²/2) dt ,
```
extended as an odd function. It vanishes at zero, has matching first derivatives there, and has |f''|≤1 and bounded |f'''| on either open half-line, directly by integrating t² or t³ against exp(−t²/2). In particular f' is globally 1-Lipschitz. Couple X/σ and X*/σ and apply the equation. Since E|ε_i a_i−U_i|=a_i, the first bound is
```
|E|X|−σ√(2/π)| ≤ (Σ a_i³)/σ² ≤ A.
```
This avoids smoothing the cusp.

Symmetry improves this to O(A²/σ). If A≥σ/2 the last bound suffices. Otherwise condition on the omitted sum Y_i. On |Y_i|>a_i, Taylor-expand f' at Y_i/σ to first order. The two perturbations have mean zero, and the bounded half-line f''' gives a difference O(a_i²/σ²). On |Y_i|≤a_i the Lipschitz bound gives O(a_i/σ). The variance of Y_i is comparable to σ² and its Berry–Esseen error is O(A/σ), by the [independent-summand Kolmogorov bound, Chen–Goldstein–Shao, Theorem 3.6](https://sites.stat.washington.edu/jaw/COURSES/520s/523/HO.523.20/CGS-Chapter3.pdf#page=10). Thus the probability of the exceptional interval is O(A/σ), including any endpoint atoms. Average over the replacement index and multiply back by σ to get O(A²/σ). The O(A²/σ) order is sharp for general symmetric banks: for even n equal weights A, E|X|=nA·2^(−n)binom(n,n/2), whose central binomial expansion differs from σ√(2/π) by a nonzero constant times A/√n. Applying this to a_i=p_i/2 on either the full bank or its large-sheet subbank replaces the smoothing error. The [finite lower bound](https://github.com/eliottcassidy2000/math/blob/9a070f5283acf17e71e24d150c3a747be97eb96b/research/mixed_prime_global_gaussian_lower_bound_for_first_primes_20261214.md) retains the large-sheet variance, and √(Q−Q_small) differs from √Q by O(Q_small/√Q). That subbank has variance comparable to Q by the prime number theorem.

## Price the relay to order P

Use [Ramanujan’s fixed-control variant](https://github.com/eliottcassidy2000/math/blob/8b6fdf8de471ecfd1a32ab0e38ba6d4ea3583af3/research/ramanujan_mixed_prime_fixed_small_relay_third_order_upper_20261214.md) of the [three-weight parity relay](https://github.com/eliottcassidy2000/math/blob/afe1a0cf15434aabe3b89d24a7ceaef70af73af5/research/mixed_prime_parity_relay_closes_global_gaussian_asymptotic_20261214.md), without changing its exact parity certificate. Its cutoff t=2b is the first multiple of 60 at or above the prime where the uncontrolled cumulative sum crosses S/2. The prime number theorem by partial summation gives Σ_{p≤x}p ∼ x²/(2 log x) ([NIST §27.2](https://dlmf.nist.gov/27.2)), hence t/P→1/√2. The first control a is fixed at 30, so both controlled triples add total weight t+O(1) relative to the original trio; write S'=S+t+O(1) for the modified sum. Their largest weight is still P for large n. The relay gives one eligible integer center c=S/2+O(P); equivalently c−S'/2=O(P).

For either weighted star let Y be its maximum selected weight and X' its centered signed half-sum. The selected residual is R=S'/2+X'−Y, so its cost is S'/2+E Y+E|c−R|. We have E|Y−P|=o(P): for every fixed η>0 the number of unchanged primes above (1−η)P tends to infinity, so with probability tending to one Y≥(1−η)P. Replace Y by P in the absolute-deviation term with o(P) error. Set d=c−S'/2+P=O(P). By symmetry of X',
```
0 ≤ E|X'−d|−E|X'| ≤ |d| Pr(|X'|≤|d|) = O(P²/sqrt(Q)).
```
The probability estimate again uses the independent-summand Kolmogorov bound; no independence between X' and Y was required. The controlled triples change Q by O(P²), so the absolute-value estimate gives E|X'|=√(Q/(2π))+O(P²/√Q). Since P=o(√Q), the eligible star has cost S'/2+P+√(Q/(2π))+o(P). Substituting S'/2=S/2+t/2+O(1) proves the claimed upper coefficient. The extra t/2 is the price of this relay's increased total weight, not a proven inevitable penalty for attaining the denominator.
