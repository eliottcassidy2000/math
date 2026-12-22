# A weighted endpoint kernel raises the cubic carry bound above 4.3201

Let τ=log(17)/log(81/64). For the unrestricted critical marked-word problem, the [Legendre endpoint argument](https://github.com/eliottcassidy2000/math/blob/dadeef8a64e7c0c2089c07b265286da78de67ff6/research/principia-critical-marked-carry-legendre-cubic-constant.md) can be sharpened to

    liminf L_min(r)/r³ ≥ 125τ/348 = 4.3201349…

Use the same m=floor((r+1)/2) and A=(L−1)/m², but replace the flat kernel by
```
Q_m(x)=m^(-2) sum_{k=0}^{m-1} (2k+1)(1−3(k/m)²/10) P_k(1−2x).
```
Its square has degree <r. Orthogonality gives m² times its integral tending to ∫_0^1(1−3t/10)² dt=73/100. The variation stays bounded: the weights lie in [0,1], so the same derivative triangle bound as in the linked proof gives ||Q_m'||_2=O(m), while ||Q_m||_2=O(1/m). Thus the discrete total divided by A tends to 73/100; the earlier finite cubic bound guarantees A→∞.

With v=m²x the coefficient limit from the shifted Legendre expansion now becomes
```
F(v)=sum_{j>=0} (-v)^j/(j!)² [1/(j+1)−3/(10(j+2))].
```
Indeed, the weighting replaces the limiting integral of 2t^(2j+1) by that of 2t^(2j+1)(1−3t²/10). The same summable coefficient domination gives uniform convergence on bounded intervals. The bracket is positive and decreases with j (it is a moment of a nonnegative weight), so for 0≤v≤87/125 the alternating cubic truncation is a positive lower bound:
```
17/20 − 2v/5 + 31v²/480 − 19v³/3600.
```
Its squared mass on that interval exceeds 73/200, exactly:
```python
from fractions import Fraction as Q
c=Q(87,125)
a=[Q(17,20),Q(-2,5),Q(31,480),Q(-19,3600)]
assert sum(x*y*c**(i+j+1)/(i+j+1)
           for i,x in enumerate(a) for j,y in enumerate(a))>Q(73,200)
```
Consequently the weighted test puts strictly more than half of its discrete mass in the first cA digits. The known near-cap positive prefix through κr for every κ<τ therefore forces cA>κr−O(1). Letting κ increase to τ gives the result. This does not identify the optimal kernel or give a matching upper bound.

Three archive connections: [pointed lattice shells](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/lattice_pointed_shells_liu_golden_boundary_20261201/README.md) suggest measuring mass in a specified direction rather than only total energy; the [routed tournament observer](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_routed_observer_target_selective_20261209.md) suggests paying for only that readout by reweighting the same coordinates, with no degree increase; [modular return debt](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/modular_return_debt_20261004.md) suggests comparing the marked prefix credit against the entire worst-case tail. This is a finite-word carry result, not an estimate at Principia’s pinned phase.
