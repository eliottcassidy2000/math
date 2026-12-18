# Exactly how many cell moments first help a Gilbreath stencil

**PROVED in the derivative-energy model, not for actual prime gaps.** For a depth-k absolute-difference pyramid on k+1 equally spaced sampled values, pin both endpoint values and also pin the first r continuous algebraic moments of the perturbation on the whole cell (including the mean if r is positive). Its sharp squared universal gain is unchanged from the unpinned derivative bound for **r ≤ k−2**. It strictly drops as soon as **r = k−1**, and remains strictly below thereafter. No noise is included here. This combines the [pinned irregular Pascal partition](https://github.com/eliottcassidy2000/math/blob/66737dbf172d521654d7af232773426b1929894a/research/hardy-gilbreath-pinned-irregular-pascal-partition.md) with the [separation of aggregate and named samples](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/research/selberg-gilbreath-sharp-atomic-trace-blind-difference.md) suggested by [Shaibat's Selberg preprint](https://hexagonmath.org/2612.03803v1). The preprint's degree claim is not verified here.

## Exact projection for arbitrary physical gaps

Let the physical cell be [0,L], cut by the k gaps, and write g=u' for the continuous perturbation field. The endpoint constraints u(0)=u(L)=0 impose ∫g=0. If ∫ x^a u(x) dx = 0 for a=0,...,r−1, integration by parts additionally fixes ∫ x^(a+1) g(x) dx = 0. Thus g lies in the orthogonal complement of the polynomials of degree at most r in L²[0,L]. Denote their orthogonal projector by Π_r. Every sign vector b with b_j=±binomial(k−1,j), 0≤j<k, defines the first-difference functional with derivative coefficient B(x)=b_j on gap j. Then the sharp squared gain under ∫g²≤1 is exactly
```text
max_b ||B − Π_r B||².
```
The proof is the same box argument as for pinned endpoints: every linear chart has coefficients in the Pascal box, this quadratic expression is convex, and every vertex of the box is realized by choosing the signs of initial increments independently on a sufficiently scaled strictly convex difference word A·2^j. The maximizing perturbation is the normalized projection. Scaling A keeps the segment in its chosen chart. The bound then applies globally by piecewise linearity along a line segment.

For example at r=1, let h_j be gap lengths and s_j left endpoints. Orthogonalizing on {1,x−L/2} gives the explicit expression
```text
Σ h_j b_j² − (Σ h_j b_j)²/L
            − 3(Σ h_j b_j(2s_j+h_j−L))²/L³.
```
At (h_0,h_1,h_2)=(1,1,4), the endpoint-only winner (1,2,−1) has value 53/6. With an exact mean the optimizer switches back to (1,−2,1), with gain 51/8. The four gains in sign order (+++),(++−),(+−+),(+−−) are (51,275,459,299)/72, so the old winner drops to 275/72. This example is a synthetic physical chart, not an actual prime sample.

## Sharp cutoff on equal gaps

Take gap length h, so L=kh. The unpinned squared gain is h·binomial(2k−2,k−1). For the alternating b_j=(−1)^j binomial(k−1,j), integration over gap j of any degree-r polynomial in x gives a polynomial in j of degree at most r. At r≤k−2 the pairing with b vanishes by the (k−1)st finite-difference identity. Thus this vertex retains the entire unpinned gain, even with perfect moments at all those degrees.

When r=k−1, no nonzero piecewise-constant B on the k gaps can be orthogonal to the entire polynomial space, *even for irregular gaps*. One hand proof picks a polynomial with one simple root at each physical cut where B changes sign (ignore any zero gaps of B, locating a root between consecutive nonzero intervals of opposite sign). It has degree ≤k−1, and its sign then agrees with B on every nonzero gap after a global choice of sign. Their inner product is strictly positive. In particular each Pascal-box vertex loses a positive amount at r=k−1, and the finite maximum strictly drops. This supplies both the exact onset of useful polynomial information on a uniform chart and the warning that pinning many smooth summaries may leave the principal discrete perturbation untouched.
