# The bits carrying the Rule 150 mean have exact, nonzero correlations

The uniform-address [typical growth](https://github.com/eliottcassidy2000/math/blob/a8f24d53b6d1c2f4452944ff1690beb0089d9f80/research/rule150-typical-active-lane-lyapunov-rate.md) is below the Fibonacci mean. Sampling a distance in proportion to its active-lane count produces a different bit process. Deep in the address, away from both ends, that process is stationary, each bit is individually fair, but paired bits are positively correlated:
```
E[epsilon_i epsilon_(i+l)] = [(1−1/φ)/(1+1/φ²)] φ^(−l−1),   l≥1.
```
Here epsilon is +1 on bit 0 and −1 on bit 1. The limit is for any fixed local window whose distances to the leading and trailing ends both grow. In particular the rare distances that account for the mean cannot be modeled by independently biased bits: every single-bit marginal is fair in the bulk.

**Transfer proof.** Use coordinates s=x+y, d=x−y, z=J, so the fair mean operator A and half-difference D for the two child maps are
```
A(s,d,z)=(s+z,d,s),      D(s,d,z)=(d,s−z,0).
```
The Perron right vector of A is v=(1,0,1/φ) and the positive left weight is W=s+z/φ. The other two eigenvalues are 1 and −1/φ. For the law on k-bit addresses proportional to final M=x, replace the factors in A^k at any chosen bits by D to obtain the signed numerator; the denominator is the final x read of A^k applied to the singleton register. Normalize by φ^k. The leading and trailing stretches of A converge to the Perron projector vW/W(v), so every fixed-window limit exists and is invariant under translating the window. With one D, the result is zero, since Dv=(0,1−1/φ,0) lies in the antisymmetric coordinate and W kills it. Between two D's that coordinate is unchanged by A. Applying D again sends it to (1−1/φ,0,0); division by φ^(l+1)W(v) gives the stated correlation.

The same calculation covers every signed cylinder. Write the symmetric restriction of A in coordinates (s,z) as B=[[1,1],[1,0]], and let q=(1,−1) and e=(1,0)^T. All odd correlations are zero. For 2r marked indices i_1<...<i_(2r), put g_j=i_(j+1)−i_j−1. Then
```
E[product epsilon_(i_j)]
 = [(1−1/φ)/(1+1/φ²)] φ^(−(i_(2r)−i_1+1))
   product_(j=1)^(r−1) (q B^(g_(2j)) e).
```
Odd-numbered gaps carry an antisymmetric register, whose unnormalized transfer is the identity; even-numbered gaps carry the Fibonacci pair. Thus the distinguished comparisons have alternating kinds of gaps, without an independent-bit approximation. This is a weighted Rule 150 lane-count result, not an assertion about the nonlinear Rule 30 center.
