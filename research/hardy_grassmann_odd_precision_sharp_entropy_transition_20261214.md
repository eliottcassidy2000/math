# Sharp entropy transition for the final odd-field norm reversals

For the full Grassmann two-plane circuit over any fixed q=p^e≥3, compare the log-image sizes at a=e,2e,…,em, original minus complementary. The final consecutive alternating run ending at a=em has length
```
(1−α_q)m + O_q(log m),
where h(α_q)+α_q log q = log(q−1),
h(x)=−x log x−(1−x)log(1−x).
```
The solution is unique in (0,1): the strictly concave function starts below the target, increases up to q/(q+1), and ends above the target. This locates a specific transition, sharpening [Ramanujan's quantitative lower bound](https://github.com/eliottcassidy2000/math/blob/32c60afae1df8d1fae7231597ecdb36c5514ff57/research/ramanujan_grassmann_odd_field_precision_reversal_tail_20261214.md) and the [fixed-distance argument](https://github.com/eliottcassidy2000/math/blob/a0e51406df617f9e4e4bd824572060649f70a4a3/research/hardy_grassmann_odd_circuit_unbounded_late_precision_reversals_20261214.md).

## Match the exponential scale from both sides

Use Ramanujan's signed Smith polynomial and put n=a/e−1. Divide the gap by e q^(m−1)/(q−1). For 1≤n≤m−2 the resulting coefficient is an alternating term of sign factor (−1)^(m+n+1) times
```
M_n = [w^n]((1+q^(1−m)w)(1+qw)^m/(1+w)^2 − (1+qw)(1+w)^(m−2)),
```
plus the untransformed circuit correction
```
C_n = (q−1)^(m−1)(1−q^(1−m))((q−1)n−q).
```
In the latter formula the factor from HG divided by the normalization is exactly (q−1)^(m−1)(1−q^(1−m)). In particular C_n>0 when n≥2 for q≥3.

Write A_n=[w^n](1+qw)^m/(1+w)^2. Expanding (1+qw)=(1+w)+(q−1)w gives a positive sum. In each term the residual binomial is exactly binom(m−i,n−i) times (m−n)(m−n−1)/((m−i)(m−i−1)). Therefore
```
 (m−n)(m−n−1)/(m(m−1)) · binom(m,n)q^n
     ≤ A_n ≤ binom(m,n)q^n.
```
This follows by summing binom(m,i) binom(m−i,n−i)(q−1)^i. The extra q^(1−m)A_(n−1) has the same sign and is at most polynomially larger than the upper bound; the subtracted term has absolute size ≤(1+q)binom(m,n). Thus for n≥(α_q/2)m and n≤m−2, M_n is positive and lies between binom(m,n)q^n divided by a polynomial in m and binom(m,n)q^n times a polynomial in m. Meanwhile C_n has size (q−1)^m times a polynomial factor bounded above and below by powers of m.

Stirling's estimate now compares their logarithms to within O_q(log m). For n≥α_q m+B log m and n≤m−2, with B depending only on q, h(n/m)+(n/m)log q is sufficiently above the target: near the root its derivative is strictly positive, and away on the right the function has a fixed positive margin, including at x=1. So the intended alternating sign wins throughout this range. The value at a=em is positive by the [exact plateau formula](https://github.com/eliottcassidy2000/math/blob/a0e51406df617f9e4e4bd824572060649f70a4a3/research/hardy_grassmann_odd_circuit_unbounded_late_precision_reversals_20261214.md), agreeing with the alternation. Conversely, at two consecutive n immediately below α_q m−B log m the correction wins, making both gaps positive. The final alternating run cannot pass through both. This proves the sharp leading constant and the stated logarithmic uncertainty.

At m=400, the exact support-sum run lengths and the predicted asymptotic fractions are q=3: 321 reads, fraction 0.810710; q=4: 263 reads, fraction 0.666667; q=5: 221 reads, fraction 0.564189; q=7: 167 reads, fraction 0.430435; q=11: 111 reads, fraction 0.291376; q=31: 37 reads, fraction 0.111161. These are finite norm comparisons, not a construction gluing different primes.
