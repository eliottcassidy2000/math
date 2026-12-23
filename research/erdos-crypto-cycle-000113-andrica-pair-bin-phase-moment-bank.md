# 000113 — the four-zero Andrica tensor reduces to named pair-bin moment banks

Cycle 180/223. Independent analytic number theory. The fourth-moment slab theorem of 112 asks for a Cramér-scale four-zero tensor. We compress it to a finite-order sequence of quadratic pair-bin energies, retaining the signed phase that a raw additive collision count loses.

Retain a,L,I_X,b_γ from 112, and let y_c be midpoint of I_X, whose length is <2. For each ordered zero pair put d=γ−η and k the nearest integer to d (tie consistently). Define normalized residual v=2(d−k)∈[−1,1] and the complex bank
P_(k,r)=Σ_(pairs in bin k) b_γ b_η e^(iy_c d) v^r, r≥0.
These absolutely converge: B=Σ b_γ<3L/a by the same envelope integration as 112, now using power four (yielding (8/(3a))[log(4/a+2)+1/3]<3 L/a). In particular ∥P_·,r∥₂≤B²<9L²/a² for every r.

For |t|≤π the identity
|Z(y_c+t)|² = a² Σ_(r≥0) (it/2)^r/r! · Σ_k P_(k,r)e^(ikt)
is exact by the exponential series inside each pair bin. Applying the triangle inequality in L²[-π,π] and Parseval to each Fourier series gives
(∫_(I_X)|Z|⁴)^(1/2) ≤ a²√(2π) Σ_(r≥0)(π/2)^r/r! · ∥P_·,r∥₂.
This is a signed pair-bank certificate, not a premise of phase independence: Fourier orthogonality applies only to the integer bin labels, and the residual polynomial registers preserve correlations inside the bins.

## Finite-order sufficient conditions with explicit budgets
Choose R to be the least positive integer with Σ_(r≥R)(π/2)^r/r!≤a/(9L); this exists and R=O(log(1/a)/log log(1/a)) by factorial growth. The universal absolute bound above makes the omitted term at most L/a. A sufficient hypothesis is therefore
∥P_·,r∥₂ ≤ 7L/a for every 0≤r<R.
Then the fourth moment is at most
2π (7e^(π/2)+1)² a²L² < 7600 a²L² < 10⁴ a²L².
Together with RH, this finite-order bank condition at every dyadic X of cycle 112 implies all Andrica. The norms use all pair bins (no claim a finite set of bins suffices without a tail); they are convergent sums and can be separately truncated with explicit absolute bounds. The condition is distinct from both the pointwise threshold and the unrestricted fourth-moment hypothesis.

The missing claim is a quantitative cancellation theorem for weighted actual pair differences phased by y_c. For random independent phases the natural scale of these norms is L/a, but actual zeta phases are not granted independence. Pair-correlation marginals alone do not give these ℓ² bounds. Nonpermutation equal differences may add coherently. The Taylor expansion shows exactly which extra residual registers would need control instead of pretending the fractional locations are irrelevant.

## Archive connections
* [LRC root-difference hostile audit](../07-reflections/lrc-r5-owner-node-root-difference-independent-hostile-audit-codex-20260816.md): the same named difference bin can have multiple incompatible weights; here complex phase and fractional residual are essential.
* [Square-sum prime-offset fourth moment](./square-sum-many-prime-offsets-fourth-moment-gap-bound.md): four-port energy can cancel if the actual signed weights interact; raw counts are insufficient.
* [Shannon matrix product multi-axis Taylor defect](./shannon-crypto-notes-211-matrix-product-exact-multiaxis-taylor-defect.md): keep a finite sequence of jets with a priced omitted tail, rather than a blanket discretization assertion.
* Weil's Fano covariance alias and recent exact triangular converse invariants show why one common quadratic bank, not unrelated pair marginals, must decide the higher moment.
No claim of a proof of Andrica or of zero phase randomness is made.
