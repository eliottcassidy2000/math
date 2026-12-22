# The checksum framing crossover when triangle windows are rare

The [weighted exact majorizer](https://github.com/eliottcassidy2000/math/blob/95b0322eb391810090460d29e276b132fa688f5f/research/hadamard-gilbreath-1440-joint-erasure-optimal-average.md) depends on the count K of triangle windows, not on their positions. [The fixed-bias entropy law](https://github.com/eliottcassidy2000/math/blob/23fe4c4c1330294b806d5e2bb889e9d04566bd41/research/hardy-gilbreath-joint-erasure-entropy-constant.md) has a half-log framing term. There is a different crossover if the count stays of order one, as would happen for a motif mixture with triangle probability λ/m.

For m windows set K_m~Binomial(m,λ/m) and retain the weighted model's assumption of uniform words inside each product clique. Positions need not be independent conditional on K_m. Write β=log₂(3/2), q=2/3, and let G be independent geometric with P(G=d)=(1-q)q^d for d≥0. For P~Poisson(λ), put J=max(0,P−G). Then the entropy of the optimal nested checksum label is
```
m + F(λ) + o(1),
F(λ) = H(J) + β E[J] − log₂(3) Pr(J≥1).
```
For λ=1, the extra entropy tends to **1.062072028… bits** for the whole batch. Numerical values at λ=0.1 and 3 are 0.185886920… and 2.539402123… . These are not Huffman-length constants.

**Derivation.** Conditional on K=k the checksum label I is uniform up to A_k=2^m(3/2)^k. The band J_m=min{j:I≤A_j} has the exact distribution max(0,K−G), because conditional cumulative probabilities below k are q^(k−j). Within a band j≥1, the I law is uniform on A_j−A_(j−1)=A_j/3 labels, and band zero has A_0 labels. Taking entropy by bands gives the displayed functional for J_m. Binomial-to-Poisson convergence and a uniform exponential-moment bound imply convergence of the first moment and of entropy (truncate the exponentially bounded tails and pass to the limit on the finite part). This proof uses only the count law.

**Small and large intensities.**
- As λ tends to zero, Pr(J=1)=λ/3+O(λ²) and Pr(J≥2)=O(λ²) with Poisson tails. Thus
```
F(λ) = (λ/3)[log₂(3/λ)+log₂(e)−1] + O(λ² log(1/λ)).
```
A single rare triangle contributes only to the newly exposed band with probability 1/3. The half-log dependence on m disappears.
- As λ tends to infinity, the Poisson prior varies slowly on bounded shifts in its central window. The same geometric posterior proof as in the fixed-bias case gives H(P|J)=H(G)+o(1). Equivalently F(λ)=βλ+H(P)−H(P|J). With H(P)=(1/2)log₂(2πeλ)+o(1), the half-log framing term returns, now in λ (the mean number of triangles), not directly in m.

For computation, with π_j the Poisson mass let V_j=Σ_(k≥j)π_k q^(k−j). Then P(J=0)=V_0 and P(J=j)=V_j/3 for j≥1. The backward recursion V_j=π_j+qV_(j+1) is stable; summing to depth 100 is ample for the displayed decimal approximations. As always, this storage calculation assumes the guarded witness and says nothing about which switch words actually occur in a particular prime interval.
