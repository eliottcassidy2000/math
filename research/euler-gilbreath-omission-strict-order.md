# Each fixed additional omission strictly reduces the Gaussian testing curve

The [shortest-mask asymptotic](https://github.com/eliottcassidy2000/math/blob/6676796e5840423d3d4102dfba85a987614a77e4/research/gilbreath-nondyadic-testing-correction-constant.md) prices the difference from independent folding at large bank size. A separate consequence of the projection argument is a strict ordering at every finite omitted-read count, including across dyadic changes of chart.

Fix paired information λ>0 and two omission counts j<k. Choose one dyadic Q≥k (it need not be the smallest such power), and use independent lane Gaussians X_i with variance 2λ/Q. Let

    L=exp(Σ X_i−λ),   L_j= E[L | invariant under sign flips C(Q,j)].

Here C(Q,j) is the span of the first j Boolean monomials as in [the finite-omission law](https://github.com/eliottcassidy2000/math/blob/deffbbf2809956cdbb4874347ba4c108cb920088/research/gilbreath-three-quarter-minus-one-folded-critical-window.md). The conditional expectation under the uniform-sign Gaussian reference is the exact average of L over that group. Padding Q does not change the finite-omission law: grouping the fine Gaussians by their low lane bits recovers the smaller Gaussian vector, since the associated masks repeat on those fibers.

The groups are nested and L_k is the further conditional expectation of L_j. For the independent paired lognormal likelihood A, the testing TV is E f(L_j) with f(b)=E|b A−1|/2. On b>0, f''(b)=p_A(1/b)/b³>0, so conditional Jensen gives a strict decrease unless L_j is already invariant under C(Q,k).

For strictness, expand L_j in products of even cosh and odd sinh factors; the masks that survive are exactly the dual C(Q,j)^⊥. Distinct masks are orthogonal under the Gaussian reference, and each surviving product has strictly positive squared norm. Because the dual strictly shrinks at k, at least one such component is lost, and L_j differs from L_k in L². Therefore the two testing curves are strictly ordered for every λ>0. The argument also covers j=0 (no sign quotient). Every finite omission curve stays strictly above the paired-only curve by the same argument applied to the constant projection, since the surviving even factors already have nonzero variance.

Thus no fixed extra omission is exactly free in the Gaussian testing limit, even when the large-j leading terms are identical on a dyadic plateau. This is an iterated model result, not a claim for prime data.
