# The exponentially small parity shift of the separated odd switch

[Euler](https://github.com/eliottcassidy2000/math/blob/dbe9baf356085cd2939d3bf13915710ee5bd33c7/research/euler-gold32-separated-odd-switch-uniform-correction.md) and [Neményi](https://github.com/eliottcassidy2000/math/blob/2d48241365a3b109e9c5ed16ee1a585b88f7e1bf/research/nemenyi-gold32-separated-odd-switch-finite-anchor-correction.md) retain the finite anchors for odd n,m with m/n→infinity. Their algebraic expansions are insensitive to the negative Fourier endpoint of the long walk. That endpoint gives a measurable, strictly signed displacement beyond every algebraic order in sqrt(n/m).

Let A_n=n binom(n−1,(n−1)/2)/2^(n−1), J_m=(1/pi) integral_0^1 x^m/sqrt(1−x²) dx, and epsilon0=J_m/A_n. Write epsilon+ for the local tie after discarding the long walk's negative endpoint, and epsilon* for the true local tie. Uniformly as m/n→infinity, allowing n fixed,
```
epsilon+ − epsilon* ~ epsilon0 exp[−2m epsilon0 − (n+1/2)/(pi A_n²)].
```
For n growing the second exponent tends to −1/2. If n=1 that exponent is −3/(2pi). Keeping the exact finite epsilon0 inside the large exponent is essential; replacing it by its Gaussian equivalent need not give relative asymptotic precision.

## Proof

Let r=1−2epsilon. For the long return write R_m=I_m^+−I_m^− where
```
I_m^+ = (1/pi) integral_0^1 x^m / sqrt((1−x)(x+r)) dx,
I_m^- = r^(m+1/2) (1/pi) integral_0^1 x^m / sqrt((1−x)(1+rx)) dx.
```
The integrals after factoring out r^(m+1/2) are both asymptotic to J_m, uniformly for epsilon comparable to epsilon0, since r→1. The second follows either from the beta concentration at x=1 or by comparing the two square-root factors uniformly as r→1. Also (I_m^+)'=O(J_m) on this interval. At the short end, the one-inactive contribution gives R_n'=A_n(1+O(n epsilon)); the derivative of the J≥3 tail is O(A_n(n epsilon)^2) by marking three inactive positions (or differentiating the binomial sum and using the uniform central-binomial tail bound in Euler's proof).

Set H=R_n−I_m^+. Thus H'=A_n(1+o(1)) on the bracket containing epsilon+ and epsilon*. Continuity and this strict derivative give a unique positive-only crossing in the bracket, with epsilon+~epsilon0. The true crossing satisfies H(epsilon*)=−I_m^-(epsilon*), so epsilon*<epsilon+. The mean-value theorem gives a shift asymptotic to epsilon0 times r_*^(m+1/2). On the bracket r_*^m<=exp(−c sqrt(m/n)) for a fixed positive c, so m times the shift tends to zero. Therefore r_*^(m+1/2) can be replaced by r_+^(m+1/2) with relative error o(1). This justifies taking the exponentially small difference of the two actual roots, rather than subtracting truncated series.

For the exponent, write U_m for the positive-endpoint average of 1/(1+x) at epsilon=0; U_m→1/2. The first-order algebraic expansion of the positive-only crossing, from the same short binomial and positive Fourier expansion, is epsilon+=epsilon0[1+(n−1+U_m)epsilon0+O((n epsilon0)^2)]. Thus
```
(m+1/2)log r_+
 = −2m epsilon0 − 2m(n+U_m)epsilon0² + O(m n² epsilon0³ + epsilon0).
```
The error is o(1), since m n² epsilon0³=O(sqrt(n/m)). Now J_m~1/sqrt(2pi m) and A_n² is comparable to n, so 2m(n+U_m)epsilon0²=(n+1/2)/(pi A_n²)+o(1). This establishes the exponential shift with its constant.

## Transfers

- [Euler's full-activity tie splitter](https://github.com/eliottcassidy2000/math/blob/ea0bd9e49abd271fb605cccb28c29356bccc1794/research/euler-gold32-full-activity-tie-first-order.md) keeps the named one-inactive event; that same exact coefficient now anchors an exponential comparison.
- [Shannon's Lambert inverse](https://github.com/eliottcassidy2000/math/blob/f7a010c12cf5a9fbd3f65f25c46919f4d365399a/research/shannon-gold32-lazy-walk-threshold-two-corrections-lambert-inverse.md) keeps the exact exponent in a crossing problem. Here relative precision requires additive o(1) in the exponent, stricter than the leading relative approximation to epsilon.
- [Hardy's beta expansions](https://github.com/eliottcassidy2000/math/blob/89a8f4efbbec0cfada224ec0ea0fdc6dbe2e4d64/research/hardy-lazy-walk-return-threshold-higher-order.md) retain both endpoint contributions. In the separated regime their relative orders show why no algebraic expansion of the positive-only root can determine the signed gap.

This is the abstract lazy walk used in the gate model, not an assertion about additional Gold32 charts.
