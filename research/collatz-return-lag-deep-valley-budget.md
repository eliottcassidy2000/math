# A return missing the ternary clock must spend a deep valley

On either signed shortcut rail, let x_j be a nonrepeating positive orbit and M_j=4x_j+s the named table sizes, s∈{+1,−1}. Fix a height interval I=[B,B+W], and write ρ=log₃((4(B+W)+s)/(4B+s)). The [signed ternary clock](https://github.com/eliottcassidy2000/math/blob/d8a44dddb4fb657a3fb23226c93aec4a016515a4/research/collatz-signed-return-bohr-test-and-ternary-mantissa.md) gives a late-time estimate using the minimum of the entire future tail. For counting consecutive visits, it is enough to use the minimum over the **one excursion**. This yields a total budget for exceptional lags even if the tail never has an explicitly supplied lower envelope.

Put α=log₃2, θ=H₂(α) and Ψ(Y)=Y^(θ−1)/(log(2Y))^(3/2). For a universal C, if a visit at time j is followed by another at time j+k, and every height in between is at least Y, then
```
||kα|| ≤ ρ + C Ψ(Y),
```
where ||·|| means distance to the nearest integer. Also the underlying signed prediction retains one direction: on the plus rail kα−o cannot be less than −ρ, and on the minus rail it cannot be greater than ρ, where o is the odd count of that segment. No parity-word enumeration is needed for the first test.

**Budget.** For Y≤B, among *consecutive visits* to I along the entire orbit, at most O(Y^θ/(log(2Y))^(3/2)) gaps can violate this test. In particular, put Δ_K=min_(1≤k≤K)||kα||. If Δ_K>ρ+CΨ(Y), then no more than that many consecutive visits have lag at most K. In every clock interval of N steps the number of visits to I is therefore at most
```
1 + N/(K+1) + O(Y^θ/(log(2Y))^(3/2)).
```
The last term is a budget for the whole orbit, not a separate charge in each time block.

## Proof

Use the [moving-table product](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md):
```
log₃(M_(j+k)/M_j) = o − kα + Σ_(t=j)^(j+k−1) log₃(1+s/M_t).
```
The left side lies in [−ρ,ρ]. The summands have common sign s and absolute value O(1/x_t). By the [curved-ballot occupancy bound](https://github.com/eliottcassidy2000/math/blob/224d9a275e8e6b8636f887831071253ee33e21c0/research/collatz-symmetric-curved-ballot-no-loglog-loss.md), the sum of reciprocals of *all distinct orbit states* above Y is O(Ψ(Y)), by dyadic height bands. Restricting to the excursion bounds its signed correction, giving the test and directional observation.

A violating gap must contain a height below Y. Since Y≤B, it is an interior height. The open excursions between consecutive visits are disjoint in time, and the orbit does not repeat, so each violating gap can be charged to a different height below Y. This proves the budget. In a time block the other gaps are at least K+1 apart, giving the stated bound.

The [integer numerator veto](https://github.com/eliottcassidy2000/math/blob/364127c874fbbcb11002bea878caf45359dde534/research/collatz-dynamic-ternary-endpoint-occupancy-logarithmic-gain.md) controls individual short lags by the affine numerator. Here an excursion failing the phase test must instead expend a separate low landing, analogous to charging a [named carry across the table seam](https://github.com/eliottcassidy2000/math/blob/6ea08b352fbc58bff19fb41dc7b2075c5b470c40/research/collatz-two-sided-odd-tables-one-bit-seam-eighth-density.md). This controls the lag schedule on one orbit; it does not imply eventual return or convergence.

## A stronger weighted budget across the whole orbit

Sum the log-carry charges instead of just counting deep valleys. For the lags k_r between consecutive visits to I, the same signed product gives
```
Σ_r ( ||k_r α|| − ρ )₊ ≪ Σ_j 1/x_j ≪ 1.
```
Excursion interiors (with the starting endpoint included and the final endpoint excluded) are disjoint, and the reciprocal sum over the whole nonrepeating orbit is uniformly finite by dyadic occupancy. Thus if Δ_K>ρ, the number of gaps of length at most K is **O(1/(Δ_K−ρ))**, not just the weaker count from charging one deep valley per gap. In a time block of N steps the visits satisfy
```
# visits ≤ 1 + N/(K+1) + O(1/(Δ_K−ρ)).
```
If q is a convergent denominator for α and ρ≤1/(4q), take K=q−1. The preceding convergent is a best approximation of the second kind, so Δ_K>1/(2q). This gives O(N/q+q) visits along every such block. By contrast the valley-count version also tells where an exceptional excursion must go. The weighted version prices its magnitude and spends it only once per trip.
