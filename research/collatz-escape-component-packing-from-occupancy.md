# Packing distinct Collatz escape components in any height interval

On either signed shortcut rail, call two starts equivalent if their forward trajectories ever meet, allowing different times. Restrict to starts whose trajectories never repeat. Write α=log_3 2 and θ=H₂(α). For every interval I of length X, the number of distinct equivalence classes represented by starts in I is
```
O(X^θ/(log X)^(3/2)).
```
The bound is uniform in the position of I; it counts eventual-coalescence classes, not the number of starts that escape.

Choose one start in I per represented class. Its forward orbit has no repeated state. The chosen forward orbits are pairwise disjoint, by definition of equivalence (any intersection would be a meeting). Their union is forward-invariant and the successor is injective on it: inside a ray this follows from no repetition, and between rays it follows from disjointness. Apply the [symmetric two-ended occupancy bound](https://github.com/eliottcassidy2000/math/blob/c81ca424f4de3f1e8978a6eb9dd4348ebbb189e2/research/collatz-symmetric-logarithmic-barriers-sharp-log-occupancy.md) (also a [parallel proof](https://github.com/eliottcassidy2000/math/blob/dcc1e65c739970a873ffd22e5fca01d2646d9899/research/collatz-two-ended-return-barriers-sharp-logarithmic-occupancy.md)) to the union, not to each ray separately. At least the chosen starts are counted in I.

**Consequences.** For any set D of escaping starts in I, if D has size ≥δX, some single eventual forward ray has at least Ω(δ X^(1−θ)(log X)^(3/2)) starts from D coalescing into it. The pairwise meetings may occur at different times; no common lag bound follows. Each divergent component, if present, has a unique least positive start. Their set M is uniformly sparse in every translated height interval by the same argument, and Σ_(m∈M) m^(−θ) converges by dyadic summation. One can equally take arbitrary representative starts, one per component, and the same uniform estimate and reciprocal convergence apply. This invariance under changing representatives is what the marked-table presentation alone does not supply.

**Scope.** The argument does not apply to arbitrary basin representatives of periodic components: their forward tails can create an extra incoming edge at the cycle entry. Nor does it show that the number of divergent starts is small. In the extreme all divergent starts could coalesce into one class. The obstruction to a proof of Collatz is precisely that a single such class is still allowed.
