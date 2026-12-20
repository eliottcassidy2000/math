# The fair Cauchy clock has an explicit profile and a hidden information gap

The [rank-one staircase clock](https://github.com/eliottcassidy2000/math/blob/57ad422506a234892484a2cf23167f0ce879a85c/research/gilbreath-opposite-star-cauchy-rank-one-clock.md) locates its linear response in the parity of the side m; [Euler's cubic law](https://github.com/eliottcassidy2000/math/blob/119858fdb43e333e8f62c83a8bf66d9407671c7e/research/euler-opposite-star-inactive-cubic-clock.md) describes the other sheet. The active response vector has an exact coordinate formula. Writing c_j=4^(−j) binom(2j,j), it is
```
w_i² = i c_((m+i)/2) c_((m−i)/2)   for i≡m mod 2,
w_i² = 0                            otherwise.
```
Here w is the real vector at fair log-odds t=0, and the derivative of the i-th inclusion probability is w_i²/2.

## Rational interpolation

Write v_i²=2i d_i as in the Cauchy model and f_i=w_i/v_i. Solving (I+L)w=v is equivalent to
`f_i=1−sum_j v_j² f_j/(i+j)`.
The rational extension F has denominator with poles at the negative active indices, zeros at the positive inactive ones, and normalization F(∞)=1. Explicitly take
```
m even: F(z)=prod_(j odd≤m)(z−j) / prod_(j even≤m)(z+j);
m odd:  F(z)=z prod_(j even≤m)(z−j) / prod_(j odd≤m)(z+j).
```
To verify, let P(z)=prod_(j≤m)(z−j), Q(z)=prod_(j≤m)(z+j). In both cases F(z)/F(−z)=P(z)/Q(z). At an active index i the residue of P/Q at −i is −v_i² (the usual Cauchy residue sign is positive for the active parity before the leading minus). Thus the residue of F is −v_i² F(i); at an inactive index the term is absent and F(i)=0. Since F tends to 1, the partial fraction identity solves the linear system, whose solution is unique by positive definiteness. Using
`v_i²=(m+i)!/[i!(i−1)!(m−i)!]`
and splitting the products into even and odd factors gives the displayed square. The sign of w itself is the sign of F(i).

## How much information lives in a parity register?

Use Fisher information for the scalar parameter t at zero, that is, the mean squared derivative of the log probability of the observed register. For a parity register its unperturbed kernel is I/2. The first derivative of every inclusion determinant reads only diagonal derivatives, hence its whole first-order law is that of independent Bernoulli bits with the same diagonal derivatives. The score on active bits is therefore `sum_i w_i²(2X_i−1)` (verify first on inclusion events, which determine the signed derivative measure). Orthogonality under the fair product distribution gives
```
I_active = sum_(i≡m mod 2) w_i^4,
I_inactive = 0.
```
For the full register the score is D−E D, since the law is exponentially tilted by the distance D. Hence `I_full=m(m+1)/8` by the fair binomial clock. The active bits carry every *marginal* slope, but only a vanishing fraction of the full information.

In fact, with s=(m−i)/2,
```
I_active = sum_(0≤s<m/2) (m−2s)^2 c_(m−s)^2 c_s^2
         = (m/π²) log m + O(m).
```
The s=0 term is O(m). Stirling gives c_s²=1/(πs)+O(s^(−2)) and the analogous bound for m−s. Uniformly over 1≤s<m/2, (m−2s)^2/(m−s)=m+O(s). Summing the leading harmonic term and the summable errors proves the estimate. Thus the fraction `I_active/I_full=(8/π²+o(1)) (log m)/m`. The additional information is only available when the two registers can be observed together. This is a quantitative instance of the [marked atlas's joint read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), on uniform paths at binomial time rather than on uniform interval states or actual prime runs.
