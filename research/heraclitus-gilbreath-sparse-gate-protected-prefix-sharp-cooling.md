# Sparse gate faults with a protected prefix: sharp cooling at every budget

Extend [Euclid's exact loss for a true boundary gate fault](https://github.com/eliottcassidy2000/abstract-structures/blob/b44b5765a1ea4b108d847b3b8b84eedec84c7aa8/abstract-concepts/gilbreath-boundary-copy-finite-gate-defect-exact-rate.md). The boundary-only flip allows the rate 1/3, but that is not available when the actual boundary source is known. The substitute cost has exact doubling thresholds.

Let the pristine gate at the spike be the period-three binary trace 011. The gate row may be flipped in at most s of the first P=2^k input sites, with positions 0 through 2^h−1 protected (0≤h≤k). Keep the same marked spike update and arbitrary binary height tail as in the source model. Write

    d = min(k−h, floor(log₂(s+1))).

The least possible asymptotic loss per double-step before cooling, optimizing the allowable faults and binary tail, is exactly

    (1 + 2^(−d))/3.

It is attained by choosing d distinct high binary coordinates, flipping the sources indexed by every **nonempty subset** of those coordinates, and copying the resulting gate into the tail. Thus for a protected boundary and enough available coordinates, 0 flips leave rate 2/3, 1–2 flips permit 1/2, 3–6 permit 5/12, and 7–14 permit 3/8. A single nonboundary change does **not** recover the unprotected rate 1/3. These are sharp steady-state loss rates; transient elapsed time differs from the rate prediction by a bounded number of steps at fixed P.

## Boolean-cube bound

For a multilinear F₂ polynomial Q in k bits with Q(0)=1 and m nonzero monomials, the number of inputs with Q=1 is at least 2^(k−floor(log₂m)). This is a sparsity statement, not the usual degree bound. Induct starting at k=0; write Q=A+tB. If B(0)=0 then both slices A and A+B have constant coefficient 1 and at most m monomials. Induction on each (or the immediate trivial bound if the numerical RHS is below 1 per slice) gives the claim. If B(0)=1, both A and B have constant coefficient 1 and their coefficient-support sizes sum to m; the smaller has at most floor(m/2). The total slice weight, wt(A)+wt(A+B), is at least max(wt(A),wt(B)), using the binary Hamming triangle inequality for B=A+(A+B). Apply induction to the smaller coefficient support. Equality at powers of two is witnessed by the product of 1+t_i over the chosen coordinates.

## Translation back to the spike

The Lucas transform of a fault set on P addresses is F(t)=Σ_{j flipped} Π_{i∈bits(j)} t_i. Its complement Q=1+F has constant coefficient 1 and at most s+1 monomials. Protection also forces Q=1 on the full 2^h-input subcube where the high k−h coordinates are all zero. Therefore wt(Q)≥max(2^h,2^(k−floor(log₂(s+1)))), and the product construction with d chosen high coordinates attains the larger lower bound. The gate weight in the joint 3P period is 2P−wt(F)=P+wt(Q). The copied binary tail realizes that exact cumulative loss; any mismatch adds a nonnegative loss before cooling. For finite spikes this statement can be read in the limit as starting height increases with the same periodic loss tape; a finite target time uses only its finite Pascal cone. This does not assert that an actual prime wall has a binary tail, this pristine gate, or this sparse a discrepancy budget.

A complete check through k=4 evaluates all 32,768 coefficient vectors with constant coefficient 1 at k=4, as well as the three smaller cubes, and agrees with the minimum at every m. The elementary induction supplies the all-size proof. The same bound is a first-step certificate when prefix bits are pinned in the existing prime-gap Pascal cone work: distinguish actual flips from noisy reports, and do not give the adversary the protected boundary flip.
