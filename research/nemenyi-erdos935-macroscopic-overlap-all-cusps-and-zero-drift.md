# Every macroscopic overlap cusp is a half-integer, and its zeros drift

For the [macroscopic overlap correction](https://github.com/eliottcassidy2000/abstract-structures/blob/fd53438515f5c11b0d86159305602212d7a2f1d7/abstract-concepts/erdos935-macroscopic-overlap-cusp-bernoulli.md) F(a), every interval [n,n+1], n≥1 integral, has a unique maximum at n+1/2. For all sufficiently large n there are exactly two zeros in that interval. Put t_0=(9−sqrt(39))/12. Their phases relative to n tend to t_0 and 1−t_0, but both are displaced **to the right** by the same first-order amount:
```
t_left = t_0 + K/n + O(n^(-2)),
t_right = 1−t_0 + K/n + O(n^(-2)),
K = −2 B(t_0)/A'(t_0) >0,
A(t) = −B₂(t) + B₂({2t})/8,
B(t) = −2 B₃(t)/3 + B₃({2t})/24.
```
Here B_j are the usual Bernoulli polynomials, periodically evaluated. This is a statement about the limiting phase function, not an error estimate for finite prime windows.

## Monotonicity between every pair of endpoints

The exact derivative formula of the cited note, with b=2n+2, subtracts 3/b−1/(b−1) from log(1+1/a) in the first half, and 3/b−1/(b+1) in the second. At the seam the logarithm is log((b+1)/(b−1)). It exceeds 2/b, whereas the first derivative's subtracted constant is 2/b−1/[b(b−1)]. In the second half the logarithm is at most its seam value, which is less than 2/b+2/[3b(b²−1)] by the power series of 2 atanh(1/b). This is less than the second subtracted constant 2/b+1/[b(b+1)] when b≥4. Thus the first half rises strictly and the second falls strictly. This works at each integer scale, not just at the first cusp.

## Bernoulli profile and zero drift

Let J(a)=2I₁(a)−I₁/₂(a) in the cited notation. One more integration by parts with the bounded periodic Bernoulli primitives writes J(a)=A({a})/a+B({a})/a²+C({a})/a³+O(a⁻⁴), with C a bounded periodic function. The first two coefficients are those displayed above. Since the phases at a and a+1 agree, subtracting gives
```
F(a) = A({a})/a² + [2B({a})−A({a})]/a³ + O(a⁻⁴).
```
The expansion is uniform in phase: write I_b(a)=a∫_(a/b)^∞ B₁({s})s^(−2) ds and use the successive periodic primitives B_j/j. On the first half A(t)=−t²/2+3t/4−7/48, so its sole zero is t_0; on the second A(1−t)=A(t). The two endpoints are negative and the cusp positive by the leading term for large n, yielding exactly two zeros by strict monotonicity. Expanding the uniform formula at the simple zeros gives the stated shift. The reflection reverses both A' and B, so it preserves the shift. Finally on the first half B(t)=t(1−2t)(4t−7)/24<0, while A'(t_0)>0, proving that both shifts go right.
