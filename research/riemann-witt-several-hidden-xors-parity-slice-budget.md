# Several hidden XOR measurements factor into conditional parity banks

The [single missing top-XOR budget](https://github.com/eliottcassidy2000/math/blob/cd7f0921c94540b0bfce959760199e1a3188eb64/research/split-witt-top-xor-budget-four-through-eight-names.md) generalizes exactly when the unreported subsets form a Boolean interval. Anchor one named word at zero. Split the remaining names into a fixed core C of size r≥3 and k free names F. Record all subset XOR weights **except** those indexed by C∪J with J⊆F. Keep the ambient width and require minimum named pair distance d. Put W=2^(r−1).

The possible joint differences of the 2^k hidden measurements are exactly the integer Walsh vectors
```
Δw_(C∪J) = −W Σ_(v∈F₂^k) t_v (−1)^(J·v),     t_v ∈ Z,
```
subject to the following **sharp width test**. Spend W Σ_v |t_v| columns on conditional parity banks. Then spend the smallest width of any common residual array with the leftover required distances:
- A named pair with at least one core name gets W/2 · Σ_v |t_v| distance from the banks.
- A pair made of free names or the anchor gets W · Σ_(v: v_i≠v_j) |t_v|, with the anchor's bit fixed at zero.
- Subtract that contribution from d for each pair, truncate below at zero, and solve the resulting ordinary binary cut-cover problem for the residual columns.

This is a jointly necessary and sufficient budget, not independent bounds for each unreported number. Even integrality couples the reports: the displayed Walsh transform must have integer inverse t_v.

## Exact decomposition

Let m(u,v), m′(u,v) be the two integer histograms of coordinate columns, where u records the core bits and v the free bits. A subset XOR weight is half the total width minus half the corresponding Walsh coefficient. Since the only Fourier coordinates allowed to differ contain the entire core, Fourier inversion gives
```
m′(u,v)−m(u,v) = (−1)^wt(u) t_v.
```
All t_v are integers by evaluating at u=0. Conversely this form changes only the chosen Walsh coordinates. On each slice v, cancel min(m,m′) pointwise. The unmatched columns are |t_v| copies of the even core parity bank on one side and the odd bank on the other, with their roles depending on the sign. Both banks have W columns and for r≥3 agree on every one- or two-core-bit distance count, contributing precisely W/2 whenever a core bit is involved. Free-name distances are constant within a slice. The common remainder must therefore pay exactly the deficits specified above. Conversely append any minimum residual cut cover to both banks and pad with common zero columns if needed. This proves sufficiency and necessity without treating two reports as independent.

## Two hidden measurements already have different prices

With exactly one free name, the only exceptional pair is the free name versus the anchor. If the banks already pay d for every other pair, the residual width is simply max(0,d−W|t_1|): use columns separating the exceptional pair and impose no other lower constraints. For five named points (three core names, one free, one anchor) and d=2, compare:
- t_0=1,t_1=0: the two hidden changes are (−4,−4); the exact width is six.
- t_0=0,t_1=1: the hidden changes are (−4,+4); the exact width is four.

The report magnitudes are identical, but the first parity bank keeps the free name tied to the anchor and must buy two more cuts. The distinction is a labelled geometry phenomenon, not an assertion about tournament isomorphism or cross-prime gluing.
