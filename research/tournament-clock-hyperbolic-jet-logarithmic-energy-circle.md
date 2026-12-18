# A hyperbolic locked clock has a logarithmic energy circle

The [band-edge jet circle](https://github.com/eliottcassidy2000/math/blob/07a1fe2d3855f98964bc68638abd768f9602c4a5/research/tournament-clock-second-jet-recovers-marked-energy-circle.md) comes from periodic energy weights. Beyond a band edge the mode has real multiplier μ with |μ|≠1, so the weights are not periodic: they multiply by μ² per period. The correct circular coordinate is logarithmic. This supplies the heterogeneous, non-band-edge version of the marked inversion.

Fix a marked zero as origin, normalize the real locked mode x on that lift, and use positive masses. Let E be the energy sum of m_j x_j² in one period, and e_i the cumulative energy to marked zero i from the origin. Put q=μ² and F_i=E+(q−1)e_i. Then F_i is exactly the energy in one period starting at i; on the lifted line F_(i+p)=q F_i. The circle coordinate is
```
θ_i = log(F_i/E)/log(q)  mod 1.
```
It increases strictly with physical order even for 0<q<1. Changing the origin changes the logarithmic coordinate by a common translation, since continuing the first-period energies gives the same F up to the physical period scale.

## Normalized jets

Let J_i be the first Taylor coefficient for a unit switch at zero i and J_S the first potentially nonzero coefficient (order |S|) of the mixed trace response for any nonempty marked subset S. Put A_i=x_(i+1). The differentiated Wronskian and the [mixed-jet gap factorization](https://github.com/eliottcassidy2000/math/blob/92555c053a7d3be0991c9d31f36474a33e7d699a/research/tournament-clock-hidden-mass-mixed-jet-order.md) give
```
J_i = −λ₀ F_i/(μ A_i²).
μ^(1−k) J_S / ∏_(i∈S) J_i
  = ∏_(successive i,j in S cyclically) (q^(θ_j−θ_i)−1)/(q−1),  k=|S|.
```
For a wrapping gap, use the next physical copy of j and continue θ by +1. Indeed its energy is (F_j−F_i)/(q−1), and its continuant derivative is that energy divided by A_i A_j. The wrapped copy contributes exactly one extra μ in the full denominator.

In particular for a pair at circular separation Δ, the normalized pair response equals
```
[(q^Δ−1)(q^(1−Δ)−1)]/(q−1)²
  = [q+1−q^Δ−q^(1−Δ)]/(q−1)².
```
This is symmetric and strictly increasing for 0≤Δ≤1/2, since q^Δ+q^(1−Δ) decreases there. Thus the same anchor/pivot method recovers the logarithmic circle up to reflection and rotation in at most 2n−3 pair reads. Given a physical cut and orientation, the original cumulative energy fraction is (q^θ−1)/(q−1). The inverse does not pretend the raw energy itself is periodic. As q tends to 1 the distance law limits to Δ(1−Δ), recovering the effective-resistance band-edge formula. All higher leading mixed coefficients are then forced, not the entire Taylor series.

For example, with λ₀=1, d=2 and period-five masses at phases 0,…,4 equal to (1,2,1,5/2,4), the locked solution begins (0,1,0,−1,1/2,0,−1/2). It has μ=−1/2. The two marked zeros give E=11/2, e_2=2, F_2=4, and normalized pair response 7/22. The ordinary evenly periodic energy formula would not give this ratio.

This is an exact reconstruction for one marked Floquet line, not arithmetic Frobenius gluing.
