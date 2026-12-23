# Width-zero global determinant: quantitative Dickman limit and a named largest-prime recursion

Cycle 117/223 · 000102 (manifest only; independent arithmetic probability). Prior 101 shows independent prime charts at width≥1 give finite global determinant. Width zero is not merely divergent: its finite-prime cutoffs have an exact limiting geometric recursion.

At primes p≤Y independently sample square Haar n×n Z_p matrices (n≥1, even n=∞ via the stabilized geometric law), with valuation S_p. Put L=log Y, D_Y=∏p^{S_p}, T_Y=log D_Y/L. Then for every fixed s≥0, uniformly in n,
 E exp(−s T_Y) = exp{∫_0^1 (e^(−su)−1)du/u} [1+O_s(1/L)].
This is the Dickman random variable T defined by a Poisson point process on (0,1] with intensity du/u, summing the points. Its cumulants are κ_k=1/k. More strongly, the decreasing positive prime logs log(p)/L with S_p>0 converge as a point process away from zero to that process, jointly with T_Y. The largest marked log tends Uniform(0,1), and the remaining ordered prime-log register, rescaled by that maximum, independently has the original limit. Thus
 T =_d U(1+T'), U uniform, T' independent copy.
This contrasts the peer critical spine's PD(1/2,1/2) mass law: here the largest-prime scale is uniform, not a size-biased beta mark.

## Proof
Use the elementary estimate ∑_{p≤x} log p/p = log x+O(1). For completeness, log floor(x)! = ∑_{d≤x} Λ(d) floor(floor(x)/d), and Chebyshev's ψ(x)=O(x) follows from prime-power divisibility of binomial coefficients and summing dyadic intervals. Thus dividing by x and using the integral bound for log factorial gives ∑_{d≤x}Λ(d)/d=log x+O(1). All higher prime powers contribute boundedly since ∑_{m≥2}log m/m² converges. In the following, this elementary estimate is enough; no RH or distribution theorem for primes in short intervals is used.

The independent geometric determinant decomposition gives
 log E exp(−s T_Y) = ∑_{p≤Y}∑_{j=1}^n∑_{k≥1} p^(−jk)(e^(−s k log p/L)−1)/k.
All terms other than j=k=1 are O_s(1/L), because |e^(−z)−1|≤z and ∑_p log p∑_{(j,k)≠(1,1)}p^(−jk)<∞, even allowing infinite n. The remaining sum is (1/L)∑_{p≤Y}(log p/p)f_s(log p/L), with f_s(u)=(e^(−su)−1)/u extended continuously at zero. Partial summation using the preceding elementary estimate gives ∫_0^1 f_s(u)du+O_s(1/L), as f_s has bounded derivative. This proves the Laplace claim. Derivatives of the limiting log moment transform give κ_k=∫_0^1u^k du/u=1/k.

For a continuous nonnegative test function h supported in [ε,1], P(S_p>0)=1/p+O(p^(-2)) uniformly in n. Independence yields log Laplace functional ∑_{p}(e^(−h(log p/L))−1)/p+o(1) →∫(e^(−h(u))−1)du/u, by the same partial summation (first piecewise differentiable h, then uniform approximation). The expected contribution from prime logs ≤ε is O(ε+1/L); multiple valuations and all higher geometric factors contribute O(1/L) in expectation. Therefore the point process and total converge jointly, by truncating at ε and then letting ε↓0.

The maximum U in the limiting process has P(U≤a)=exp(−∫_a^1 du/u)=a. Conditional on its value, the remaining process on (0,a) is Poisson with the original intensity there; scaling by a preserves du/u and makes this remaining process independent of U. This proves the perpetuity and all named lower marks. In fact successive ordered log marks are products of independent Uniform(0,1) variables.

## Quantitative maximum
For a∈(0,1], the finite cutoff probability of no prime mark above a equals
 ∏_{Y^a<p≤Y}∏_{j=1}^n(1−p^(−j)).
For a≥log2/L, partial summation gives ∑_{Y^a<p≤Y}1/p=−log a+O(1/(aL)), and higher terms O(1/Y^a) are also O(1/(aL)). Hence P(max≤a)=a+O(1/L) uniformly there, by exponentiating (aL≥log2). For smaller a monotonicity gives the same estimate. This is a finite prime-side bound uniform in rank.

Historical roots: [totient-denominator erasure Dickman flow](https://github.com/eliottcassidy2000/math/commit/67e88ef09445c552cc6253e7a476f073f049f7af), [independent logarithmic erasure process](https://github.com/eliottcassidy2000/math/commit/6a8e84437da38b33953a507f3db7f76d94eb8ff6), [reverse perpetuity at Euler-prefix records](https://github.com/eliottcassidy2000/math/commit/af0eae6d684d2b1ca4ef0eee29e299834a3cd811). This is a rigorous independent local-chart model; it does not impose a global arithmetic coupling on actual integer matrices.
