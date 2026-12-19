# One marked shift gradient inverts the comparison law on a connected matroid

**Exact common-layer sector.** Retain the fixed ordinary column matroid from the [rank-coarea construction](absolute-shtuka-height-shift-rank-coarea-tournament-gradient.md). No Gaussian independence is assumed. Write M for the matroid, E for its ground set, r for its rank, and fix a named column e. Let X_i be real integrable scores with atomless pair differences. Set D_j=X_j−X_e for j≠e. Use shifts 0 at e and −x_j at the other columns. Write q_e(x) for the e-coordinate of the gradient of expected maximum basis weight (equivalently, its inclusion probability at those shifts).

For a rectangle B=∏_{j≠e}(l_j,u_j], take the full upper-minus-lower rectangular difference ∆_B of q_e. Then

    ∆_B q_e = (−1)^(r+1) β(M) · P(D∈B),

where β(M)=(−1)^r ∑_{S⊆E}(−1)^|S| rank(S) is [Crapo's beta invariant](https://www.math.lsu.edu/~oxley/Crapos-beta-invariant.pdf). With at least two columns this invariant is nonzero exactly when the matroid is connected. Thus a single named quota, measured under all individual shifts, determines the **joint** anchored comparison law in a connected ordinary layer. In particular it determines the law of the unshifted or shifted tournament, which depends only on differences. It does not see an arbitrary common score offset.

## Proof

At each sample, let A={j:D_j>x_j} be the rivals preceding e. Greedy retains e iff rank(A∪{e})−rank(A)=1. If any D_j lies outside (l_j,u_j], that rival's indicator is constant at both corners in its coordinate; pairing vertices of the box in that direction gives exact cancellation. Inside the rectangle, a rival precedes e exactly at the lower corner in its coordinate. So the sampled alternating sum equals

    ∑_{A⊆E−{e}} (−1)^|A| [rank(A∪{e})−rank(A)]
    = −∑_{S⊆E}(−1)^|S| rank(S).

Take expectations for the formula. Bounded rectangles determine the law. Atomless pair differences ensure the quota agrees with the gradient, but the rectangular indicator argument by itself works with any law under the named convention that e precedes any rivals tied with it.

If M is disconnected, greedy is componentwise. The whole gradient can recover the relative score law *within* each nontrivial component by applying the theorem there, but cannot identify couplings *between* the components. The entire shift functional likewise splits by component. More precisely it is determined by those component relative laws together with the one additive constant ∑_C rank(C) E[X_{e_C}], after choosing one anchor per component. Conversely, the full shift functional determines these laws and that total constant, as can be seen by subtraction of its relative-score terms. Two triangular cycles sharing one articulation vertex give an example where the graph is connected but its cycle matroid has two components and the cross-component coupling is invisible.

## Six-column tetrahedral check

The six edges of K₄ have cycle rank-three matroid with β=2 (sum the 64 subset ranks with signs). For any marked edge, 32 quota readings at the corners of a five-dimensional shift box recover its probability after dividing the alternating sum by 2. Exact enumeration of all 3⁵ coordinate locations relative to the box, for every marked edge, checked 1,458 deterministic cases. If each corner quota has additive error at most ε, the recovered probability has error at most 16ε for this matroid (in general 2^(|E|−1)ε/β).

This reverses the earlier rank-coarea computation *provided* one fixed common ordinary layer law exists. It does not create such a law from the arithmetic source or make its local pair marginals sufficient. It gives a concrete consistency test: for every box, the signed mixed difference of the source quota would have to be a nonnegative, additive box charge with total β(M), and any claimed common law has to agree with that unique reconstructed comparison law.
