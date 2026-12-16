# A diameter and orientation barrier for deletion-proof Gilbreath templates

[The actual-prime tall-triangle construction](https://github.com/eliottcassidy2000/abstract-structures/blob/85bec79a0221d7a231222b4311c9dca9428976f5/concepts/guarded-computation/gilbreath-consecutive-prime-triangles-sharp-power-base.md) uses a catalogue of shifts and an unknown subset selected by the consecutive-prime theorem. Its powers preserve the direction of every comparison under deletion. The following shows why a diameter-saving or a mixed-orientation variant needs more than an unknown-subset proof of this type.

## Forced diameter from the second row alone

Let x_0<...<x_(K−1) be an integer catalogue. Suppose every triple has its later gap strictly larger than its earlier gap, i.e. x_c−x_b>x_b−x_a for all a<b<c. Put y_i=x_i−x_0. Applying the triple test to (0,i,i+1) yields y_(i+1)≥2y_i+1. Since y_1≥1,
```
                         x_(K−1)−x_0 ≥ 2^(K−1)−1.
```
This is exact: y_i=2^i−1 passes every triple, because for fixed b the smallest later gap is at c=b+1 and the largest earlier gap is at a=0. If the catalogue has common spacing unit M, multiply the diameter bound by M. Reversal and sign change give the same statement for every later gap strictly smaller. Thus even the first orientation mark forces exponential diameter on a deletion-proof catalogue; one cannot get polynomial diameter with a different clever choice of shifts while preserving this triple-robust contract.

## The sharp exponential base for the full constant orientation

Fix d≥2, write x_0=0 by translation, and require the increasing pattern on every d+1-subset. The prefix of K−d+2 labels has the universal triple condition, as shown below. For i≥d−1, select the first d−1 labels followed by x_i,x_(i+1). All signed differences on this subset are positive, hence the top difference gives
```
x_(i+1) > d*x_i−C,    C=sum_(j=2)^d (-1)^j binom(d,j)*x_(d−j).
```
The offset C does not depend on i. Also C≤2^(d−1)x_(d−2). At i0=2d−2 (for large enough K that this is in the prefix), the triple condition gives x_i0≥2^d x_(d−2), so x_i0−C/(d−1)≥1 for d≥3. For d=2 the offset vanishes and the conclusion is immediate. After translating by C/(d−1), the recurrence multiplies the translated coordinate by more than d at each step. Subtracting x_i0 from the last label shows that the diameter is at least d^(K−1−i0)−1. Reflection gives the decreasing case, and the catalogue x_i=d^i gives the matching O_d(d^K) upper bound from the power argument. Thus **the minimum possible diameter has exponential base d for fixed depth d**, even among arbitrary deletion-proof catalogues, not just among geometric progressions. This does not minimize the diameter of the subset the sieve actually selects.

## Mixed orientations cannot survive arbitrary deletion at large catalogues

Suppose the positive second-row orientation holds and take L=ceil(log2 d). Choose x_0, x_L, ..., x_(dL), available when K≥dL+1. After subtracting x_0, successive positive entries in this subsequence have ratio strictly greater than 2^L≥d. For every r≤d, in the signed binomial formula for Δ^r pair its positive terms, starting at the large end, with the following negative terms. The latter coefficient is at most r times the former, while the larger label is more than d times the smaller when both are positive. A terminal zero causes no problem. Every signed difference is strictly positive. Therefore every comparison after the initial positive-gap row on this particular subsequence is increasing even in the absolute-difference triangle. The reflected statement holds if the second-row orientation is negative.

For the actual unknown-subset contract, assume only that **every d+1-subset** has the same designated orientation at every depth (and across each row). Use the first K−(d−2) labels if its second-row orientation is positive. Every triple in that prefix can be extended to a full selected subset by appending d−2 reserved labels; its ordered gaps are still the first two gaps of that subset. Thus the prefix satisfies the universal triple condition. For negative orientation reflect the catalogue first. Consequently when K≥d ceil(log2 d)+d−1, the only direction words that can hold on every d+1-subset are the two constant words (all increasing or all decreasing after the first gap row). In either direction the prefix diameter has the preceding exponential lower bound.

This is a limitation of a deletion-blind template, not a claim that real consecutive-prime triangles lack mixed orientations. It changes neither the actual-prime existence theorem nor the left boundary at the prime 2. The proof suggests that a mixed-orientation realization must either control which subsets may be selected, tolerate several possible observed orientations, or encode a mark besides a uniform orientation direction. The modulus alone cannot furnish that control.
