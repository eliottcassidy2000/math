# Odd-wheel pair readers: exact cyclic budget at every radius and distance

The [six-flag rotation budget](./littlewood-petersen-pair-rotation-symmetry-budget.md) has a uniform generalization. Consider 2a+1 rim addresses and one fixed hub, a≥2. Require each two-address cut to carry at least t independently faultable pair reports, and require the report multiset to be invariant under rim rotation. This is exactly a fault model whenever all two-site differences impose the binding demands. It is not asserting two-site differences in the nine-flag Paley code.

With s copies of whole cyclic edge orbits, the total report count is (2a+1)s. Write s=(a+1)h+r, 0≤r≤a. The **greatest** simultaneous two-cut is

`4ah + g(r), where g(0)=0, g(1)=2, and g(r)=4r−4 for r≥2.`

The smallest s reaching t gives the exact price. The entire penalty relative to the fractional uniform optimum is periodic. For nine rim addresses the residual cut gains at s=0,…,4 are 0,2,4,8,12; five more orbit copies then buy 16 units of distance. The first two orbit copies can buy only four units despite leaving multiple radii unused.

## Proof

Write z for the spoke-orbit multiplicity, x_j for the multiplicity of rim chord distance j, and X=Σ_j x_j=s−z. The rim degree is 2X+z; the hub degree is (2a+1)z. Hence a hub–rim two-cut has size 2s+2(a−1)z and a two-rim cut of class j has size 4s−2z−2x_j. For fixed z, evenly distribute the x_j across the a distances to make their maximum ceil((s−z)/a), the smallest possible. The worst two-rim cut is then nonincreasing in z, while the hub–rim cut is increasing.

For z≤h, the hub–rim cut is at most 4ah+2r; at z=h this is attained and is the smaller cut. For z≥h+1, the worst rim cut is maximized at z=h+1, provided this is feasible. When r≥1, that gives 4ah+4r−2−2[ r≥2 ], and direct subtraction shows it is no larger than the hub–rim cut there. When r=0, z=h already gives 4ah and any larger z has smaller worst rim cut. Comparing the two cases yields the formula. Reflection does not affect any edge orbit, so the same law holds for dihedral symmetry.

This uses chord distances as named physical report types, not merely as counts of equally sized orbits. Two-color marginal fairness or grouped failures would impose different constraints.
