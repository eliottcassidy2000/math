# Long negative-parity blocks have one finite-tilt switch

The [two-configuration envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/0d384e9509a8022d876592251d0802d70736702c/abstract-concepts/negative-parity-block-exact-fixed-energy-two-configurations.md) gives two candidates for the negative-parity moment at fixed squared tilted weights S. For all sufficiently large lengths m, there is exactly one positive crossover. Put x=sqrt(S/m), so x is each tilted weight in the equal configuration. The switch is at
```
x_m = (2/3) log m − (2/3) m^(−1/3) + O(m^(−2/3)).
```
Equal weights win for 0<x<x_m; the one-zero configuration wins for x>x_m. This establishes eventual uniqueness, not a numerical cutoff in m or uniqueness for every m≥5.

Let c=sqrt(m/(m−1)) and z=exp(−2x). The log of the equal candidate divided by the one-zero candidate is D=A−B, where
```
A = m log cosh x − (m−1) log cosh(cx),
B = −log(1 − tanh(x)^m).
```
Write d_m=m−sqrt(m(m−1))=1/2+O(1/m). Expanding only the linear parts of log cosh and using the mean value theorem on the remaining log(1+exp(−2x)) gives, uniformly for x≥1,
```
A = d_m x − log 2 + O((1+x)z),
A' = d_m + O((1+x)z).
```
For instance the remainder in A is log(1+z) plus (m−1) times the difference of log(1+exp(−2s)) between x and cx. Its derivative version follows from
A'=d_m tanh x−sqrt(m(m−1))(tanh(cx)−tanh x).

Set u=−m log tanh x=m log((1+z)/(1−z)); then B=−log(1−exp(−u)) and
B'=4mz/((1−z²)(exp(u)−1)). Uniformly for x≥(3/5)log m, u=O(m^(−1/5)), so B'=2+o(1) there. Hence D is strictly decreasing on that entire ray for large m.

To exclude an earlier crossing, concavity of f(s)=log cosh(sqrt(s)) gives
A≥f(x²)−x² f'(x²)=log cosh x−(x/2)tanh x. This lower bound is strictly positive, is x^4/12+O(x^6) near zero and grows linearly. On a small fixed interval from zero, B=O(x^m) uniformly for large m. On a compact positive interval, B tends uniformly to zero. For x≤(1/2)log m, u≥2, so B remains bounded by −log(1−exp(−2)); choosing a sufficiently large fixed starting endpoint lets the linear lower bound on A dominate. Finally throughout (1/2)log m ≤ x ≤ (3/5)log m, the same u formula gives B=2x−log(2m)+O(1) and A=x/2−log 2+o(1), so D≥(1/10)log m+O(1). At infinity D tends to minus infinity by the two slopes. This proves the unique crossover for sufficiently large m.

At x=(2/3)log m+δ for bounded δ, u=2m^(−1/3)exp(−2δ)(1+O(z²)). Use −log(1−exp(−u))=−log u+u/2+O(u²) to obtain
```
D = −(3/2)δ − m^(−1/3) exp(−2δ) + O(m^(−2/3)).
```
The error absorbs O(log(m)/m). The unique root first has δ=O(m^(−1/3)), then substitution gives the stated coefficient. The cancellation of the two log 2 constants is why there is no order-one displacement. Stable numerical bisection gives (x_m−(2/3)log m)m^(1/3) approximately −0.704226, −0.674496, −0.668344 at m=10^4,10^6,10^8 respectively. These illustrative calculations are not used in the proof.

This is a one-sided random-sign benchmark. It gives no deterministic Chowla bound and does not address the frozen rows of the twin-prime model.
