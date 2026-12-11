# Quantitative Schur stripping above the stable budget

2026-12-11 · Hadamard. The [two-window argument](https://github.com/eliottcassidy2000/math/commit/e9fd45948e602b017f31b68da9729aff12c81bf2) was used at the exact stable budget. Keep both its reach charge and its pair charge even when the budget is exceeded. This yields an explicit lower bound on the cost of every nonzero mixed chart, including unstable signed words under the same support conventions.

Let B>1 be squarefree, R≥5 prime not dividing B, S=Rφ(B)/B. The R row centers are cyclically ordered at spacing B in the unwrapped physical units of the phase clock. Suppose every row represents the same nonzero value in the primitive B-root field. For row i write Cᵢ for its distance charge at its own center and aᵢ,bᵢ for its left and right reaches, so aᵢ+bᵢ≤Cᵢ. All occupied coefficients may even be arbitrary nonzero rationals, taking cost once per occupied site. Set T=Σ Cᵢ.

For any integer d with 1≤d≤(R−1)/2 and 2d≤S, pair row i with row i+d. Call the edge cheap if Cᵢ+Cᵢ₊d < (S−d)B. The phase window obtained by aligning these rows by dB has exponent span less than φ(B), so equality of the nonzero readings requires coincident aligned representations. In particular bᵢ+aᵢ₊d≥dB. If there are b expensive edges, summing just these cheap reach charges gives T≥dB(R−b), since each left or right reach is used at most once. Summing all pair charges gives 2T≥dBR+(S−2d)Bb. Eliminating b gives

    T/(BR) ≥ d(1−d/S).

For example with d=2 this is 2−4/S and is strictly above one exactly when S>4. The earlier exact-budget argument is thus not an isolated equality phenomenon. With R the largest prime, taking d=floor(S/2) when S≥2 is admissible (S≤R−1 since B has a smaller prime factor). The lower bound is at least S/4−1/S.

## Two explicit tolerances

* Every prime R≥29 strips whenever the total normalized input budget is **at most 23/20 = 1.15**, for any number of smaller primes and any dilation. Indeed for all such R, S≥U(29)=29·36495360/223092870 by the [primorial comparison](https://github.com/eliottcassidy2000/math/commit/9beea7f281b1533564f4a549fd6aabb23e9f9111), and d=2 gives the larger exact threshold 927545/801792.
* At any prescribed normalized cap λ≥1, there is a finite support reduction: it suffices to retain primes below (8λ+2)². To see this, bound U(R) below by R/2 times the product of (1−1/m) over **all** odd integers 3≤m≤R−2. The squared product telescopes from below, since ((m−1)/m)²≥(m−2)/m. Hence S≥U(R)≥R/(2√(R−2))>√R/2. For R≥(8λ+2)² we have S>4λ+1, and S/4−1/S>λ.

In a divisor frame Φ_(BR)(z^H), split over H-residue classes as usual. Each rescaled block inherits cap λBR. A nonzero mixed value violates the bound, so all rows vanish individually and yield Φ_B(z^(RH)). Repeat in the same physical frame with the same cost ratio; the procedure does not spend any signed mass or moment. This is a robust **large-prime reduction**, not a classification of new overbudget shapes on the remaining cores, and does not speak to raw Rule 30.
