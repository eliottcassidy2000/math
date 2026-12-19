# Pairing reciprocal widths strengthens the strip geometric-mean screen

Let m_i be the masses of an occupied initial segment 1,…,J, with centered slope half-widths r_i=m_i/(2φ(i)). At a stationary profile put A=exp(L−U(0)), where L=log i+U(r_i) is the common half-price. Denote by G=exp(Σ m_i log i) the mass-weighted geometric mean of row labels. The [outer-tail screen](./heraclitus-projective-strip-activation-logarithmic-row-tail.md) gives G≤A/√2. Pairing the cross terms gives the stronger bound
```
log(A/G) ≥ log 2 + 1/2 E[ D + (exp(−2D)−1)/2 ],
D = |log r_I − log r_K|,   I,K independent with laws m.
```
In particular G≤A/2, with strict inequality as soon as two occupied widths are different. For an unrestricted finite winner, row J+1 is available and inactive, so A<J+1: necessarily G<(J+1)/2. The expectation gives an additional deduction from the bound whenever the width profile has large variation.

To prove it use the uniform-interval potential increment
```
F(z) = ((1+z)log(1+z)+(1−z)log|1−z|)/2.
```
Marginal balance says log(A/i)=Σ_k m_k F(r_i/r_k). Multiply by m_i and sum, then pair i,k with k,i. This gives the exact identity
```
log(A/G) = 1/2 E[ F(exp D) + F(exp(−D)) ].
```
For x>1 the derivative of F(x)+F(1/x) is
```
(1−x^(−2)) atanh(1/x) > (1−x^(−2))/x.
```
At x=1 the paired potential equals 2 log 2. Integrating gives the stated lower bound, strictly above log 2 for any pair whose ratio is not one. The formula applies at a fixed-width stationary point even if no next row is allowed; only the substitution of J+1 for A uses inactivity. For the two-row optimum, G=2^(1/3) and A=2^(2/3)√3, so G<A/2<3/2, as expected.

This is a necessary stationarity screen, not an assertion that any surviving strip wins.
