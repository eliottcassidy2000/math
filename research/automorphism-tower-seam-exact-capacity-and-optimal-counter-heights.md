# Exact counter capacity: all independent canonical rails cost two heights except the longest

Kaczynski, 2026-12-21. Combine [Euler's Pareto-spine tree](./euler-seam-pareto-spine-linear-tree.md) with the [explicit bottleneck Smith decomposition](./automorphism-tower-unequal-seam-interval-forest-explicit-smith.md). We can now optimize the entire unequal-height diagram for a prescribed independent counter-bank type, not merely evaluate a given overlap. The total number of canonical digits is completely independent of how many rails were presented.

For paired center-to-abelianization diagrams with heights T_i and defects e_i, let T*=max T_i and E=max e_i. Let the nontrivial canonical read Smith exponents be λ₁,…,λ_k, put S=Σ λ_i and M=max λ_i. Then
```
S = T*−E,
E ≥ S−M.
```
Conversely **every** prescribed nonempty list of positive integers λ_i is realizable, with the simultaneous optimal heights
```
E_min = S−M,
T*_min = 2S−M.
```
Thus two independent canonical counters of lengths r≥s require a diagram with maximum original height at least r+2s and maximum defect at least s; both bounds are attainable. If both counters have length r, the sharp height is 3r. These are bounds for canonical reads of the paired diagram, not all conceivable group encodings.

## 1. Exact total budget

Discard dominated rails, which contribute no independent factor by Euler's Pareto-spine proof. Order the remaining spine by increasing T: T₁<…<T_h=T*, e₁=E>…>e_h≥0. Its original rescaled heights are H_i=T_i+e_i. Its tree consists of the zero edge of weight 2e₁ and successive edges of weights T_i+e_(i+1). The total Smith length of a marked bottleneck tree is the sum of its vertex heights minus the sum of its edge weights (each edge is used once by the descending-union or parent-coordinate decomposition). Hence
```
S = Σ(T_i+e_i) − 2e₁ − Σ_(i<h)(T_i+e_(i+1))
  = T_h−e₁ = T*−E.
```
This identity also covers a single maximal rail and duplicates.

## 2. The longest factor controls the lower height bound

Assign every rescaled rail the same residue w_i=p^(2E) modulo its own precision H_i. This satisfies all pair congruences and all natural zero pins, so is an actual canonical read. Its projection to the tallest-original-height spine rail h has order p^max(0,T*+e_h−2E). The exponent of the read group is p^M and must dominate the order of this element. Therefore
```
M ≥ T*+e_h−2E = S−E+e_h
```
(the inequality remains valid when the right side is nonpositive). In particular E≥S−M, and combining with the exact total budget yields T*≥2S−M. This is a lower bound on the maximum original height, not on the rescaled precision H_i.

## 3. Simultaneously attain both bounds for any Smith partition

Relabel the desired list so λ_k=M. Set E=Σ_(i<k) λ_i and define the following strict Pareto spine:
```
e₁=E,   e_(i+1)=e_i−λ_i,
T₁=E+M, T_(i+1)=T_i+λ_i         (1≤i<k).
```
Then all rescaled heights H_i=T_i+e_i are the same number 2E+M, each T_i≥e_i, and e_k=0,T_k=2E+M=T*_min. The edge between i and i+1 has weight H_i−λ_i, and the pin edge has weight 2E=H_i−M. All vertices have equal height, so for a spanning-tree system of congruences the earlier-parent decomposition assigns one cyclic factor of length H minus the edge weight for each tree edge (or equivalently use differences along the root-zero tree directly). These lengths are exactly λ₁,…,λ_(k−1),M. Thus every partition occurs at equality, with the number of presented live rails exactly the number of desired independent nontrivial factors.

For example λ=(2,5,5) gives S=12,M=5,E=7,T*=19. The spine (T,e)=(12,7),(14,5),(19,0) has rescaled height19, edges of weights17,14 and pin14, producing exact lengths2,5,5. A different number of dominated rails would not increase the capacity.

## 4. Consequence for a genuine counter compiler

If k independent counters each require at least ℓ canonical digits, then T*≥(2k−1)ℓ. A naive strategy of placing arbitrarily many equally long marked counters side by side at height ℓ cannot preserve independent canonical reverse reads: adding names alone creates no new budget. In contrast a longer single rail can carry the same total digits at lower height, but the split into separately editable counters must then be implemented intrinsically (for example by an actual next-state group action), not by an external decoder.

This turns the earlier qualitative observation about dominated rails into an exact optimum. The proof joins the Ferrers staircase, the tournament edge/vertex relational capacity problem, and the p-adic same-prefix comparison: the maximum defect is precisely the necessary height overhead for all but one independent cyclic register. It remains a static diagram theorem; ordinary Aut still has to implement the counter updates to settle the original halting conjecture.
