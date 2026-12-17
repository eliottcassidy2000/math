# Third-order variance rebate for adaptive left bins

This extends [Hardy's sharp second term](https://github.com/eliottcassidy2000/math/blob/a524b07a6098df998c29d1e48fb4d1b4807c4ef3/research/hardy-artin-adaptive-bin-sharp-second-order-cost.md), after [Heraclitus's Artin mesh factor](https://github.com/eliottcassidy2000/math/blob/7c194e107d01a5fd98f060cde785fb1ab7dbcc50/research/heraclitus-artin-bin-mesh-factor-and-sharp-envelope.md). For positive decreasing C³ f on [0,X], write g=√f, y(x)=∫₀ˣg, J=y(X), M=J/R, b(y(x))=−g'(x)/g(x)² and b̄=J⁻¹∫₀ᴶ b. For R cells of lengths h_i starting at a_i, the minimum of Σ h_i²f(a_i) is
```
J²/R + M²∫b + M³[ ∫(7b²/12−b'/6) − ∫(b−b̄)² ] + O(R^-4).
```
All integrals in this display are over the mass coordinate [0,J]. Equal-mass bins have the same expansion without the negative variance term. Thus the first benefit of *unequal* mass is exactly M³∫(b−b̄)². It vanishes precisely when g is a reciprocal affine function (including constant).

## Expansion and minimization

For mass m and left mass coordinate y, invert m=g h+g' h²/2+g'' h³/6+O(h⁴) at x=x(y). The cost is m²+b(y)m³+c(y)m⁴+O(m⁵), with c=5(g')²/(4g⁴)−g''/(3g³). Replace endpoint terms with integrals on the cell:
```
cost = m²+m²∫cell b + m³∫cell d + O(m⁵),
d = c−b'/2 = 7b²/12−b'/6.
```
Here g derivatives are spatial, b derivatives in y. The C³ hypothesis makes d Lipschitz and b twice continuously differentiable.

For an optimizer all m_i=O(M): bisect a largest cell in spatial x and merge a disjoint adjacent pair of total mass O(M). Monotonicity gives a saving at least half the large cell's original cost, which dominates m_max²/2. Positive upper and lower bounds on g bound the merge cost by a constant times M². A zero cell cannot optimize since it can instead bisect a positive cell. Put δ_i=m_i−M and D²=Σδ_i². The quadratic expansion with its first endpoint term gives D²=O(M³): its error is bounded by O(M³+M^(3/2)D), since the difference between m_i²∫cell b and M²∫cell b is O(M²|δ_i|). Compare against equal masses and complete the square.

Now ∑|δ_i|=O(M) and each left endpoint differs from iM (0-based) by O(M). The summed d term is M³∫d+O(M⁴). In the b term, after extracting M²∫b, replace the rest by 2M²∑b(iM) δ_i: the δ_i² contribution and all cell-averaging and position errors are O(M⁴). Hence the grid-dependent part to third order is
```
Σ δ_i² + 2M² Σ (b(iM)−b_R)δ_i
 = Σ [δ_i+M²(b(iM)−b_R)]² − M⁴ Σ(b(iM)−b_R)²,
```
where b_R is the discrete sample mean. The last sum is the integral rebate up to O(M⁴). Taking m_i=M−M²(b(iM)−b_R) sums to J, is positive for large R, and attains the lower bound. This determines the asymptotically prescribed first deformation, not a claim that these masses exactly minimize at finite R.

A check: for f(x)=c/(u+x)² the exact cost at mass m is c(exp(m/√c)−1)². Jensen makes equal mass exactly optimal for all R, and the fourth Taylor coefficient is 7/(12c), as above.

The [cap-jump shell mesh](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-jump-witness-collisions-monotone-shell-mesh.md) motivates retaining cell integrals, the [Bring-wheel sampled Mellin calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bring-rh-rational-power-mesh-sampled-mellin.md) separates quadrature from the arithmetic application, and the [Pascal-hole right endpoint martingale](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-hole-right-endpoint-martingale.md) is a separate case where centering reveals a nontrivial variance term. There is no replacement for the common uniform-bin normalization in the Lean correlation argument here.
