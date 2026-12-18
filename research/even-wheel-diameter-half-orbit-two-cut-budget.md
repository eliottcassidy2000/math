# Even-wheel pair readers: the antipodal orbit changes the exact budget

This is the even-rim companion to [Littlewood's odd-wheel law](https://github.com/eliottcassidy2000/math/blob/c6c4181b8f532a428e987996d51f8cbaa4c3004a/research/littlewood-odd-wheel-pair-reader-rotation-budget.md). On an even rim of m≥4 points with a fixed hub, require a rotation-invariant multiset of pair reports such that every two-site cut has at least t crossing reports. Faults hit individual reports. This is an address-geometry model, not a claim about which supports appear in a Paley code.

Measure cost in units of m/2 physical reports. Budget B=(m+1)q+r, 0≤r≤m, achieves the exact greatest minimum cut
```
(2m−2) q + g(r),
g(0)=g(1)=0,   g(r)=max(r,2r−4) for 2≤r≤m.
```
At m=8 a unit is four reports and the residual ladder is 0,0,2,3,4,6,8,10,12. Adding one complete edge bundle of nine units buys exactly fourteen more. The first unit can only buy the antipodal matching, which is blind to a two-cut consisting of a diameter's endpoints.

Write z for the spoke multiplicity. At fixed z the rim degree is B−z and the hub degree is mz. Thus the hub–rim cut equals B+(m−3)z. A rim–rim cut of chord class j equals 2B−2z−2x_j, where x_j is the orbit multiplicity. Each ordinary rim class costs two units, but the diameter class costs one. Thus the smallest possible maximum class multiplicity is ceil((B−2z)/(m−1)): with capacity c per class, the ordinary classes realize every even number through (m−2)c and the diameter can supply any parity and complete the interval through (m−1)c. Hence the optimal rim–rim cut is 2B−2z−2ceil((B−2z)/(m−1)), nonincreasing in z; the hub–rim cut increases.

For z≤q, if r≠1 the best value is achieved at q and gives (2m−2)q+r. If r=1 then z=q gives (2m−2)q, while z≤q−1 is bounded by the hub cut, at most (2m−2)q+4−m. For z≥q+1, the best admissible z is q+1, giving the rim residual 2r−2−2ceil((r−2)/(m−1)), which is nonpositive for r=0 or 1, equals 2 for r=2, and equals 2r−4 for r≥3. Whenever this competes for the maximum, the hub cut is no smaller. This proves the formula. Reflection preserves all classes, so the same optimum holds for dihedral symmetry.

No fixed-address multiplication was used; the price difference comes from the diameter's nontrivial stabilizer. Compare [the projective seam symmetry test](./project-zeros-equivariant-set-section-all-prime-powers.md), [the chord square reader's distinction between individual and group faults](./chord-square-reader-grouped-critical-lambert-w-law.md), and the [one-erasure square-sum edge bank](https://github.com/eliottcassidy2000/math/blob/667ba17ace680eb0885d6fe569db801c185c1a99/research/first-25-square-sum-path-one-erasure-bank.md). The reflection, fault model and induced-support restriction are three separate operations. The formula was also checked by direct optimization over spoke multiplicity for even m=4,…,50 and budgets 0,…,500.
