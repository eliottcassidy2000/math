# Far inactive probes have the joint exponents 3, 8, 15, …

Extend [Riemann's exact reciprocal-cofactor mass](https://github.com/eliottcassidy2000/abstract-structures/blob/3e3d59f3d04bcb5b036ac9b749227c40e714ee5e/abstract-concepts/staircase-reciprocal-cofactor-total-mass.md). Fix r distinct active even sites A. Normalize the squared cofactors on (r−1)-sets of inactive sites to have total mass 1, and let N_R be the number of selected inactive sites with |j|>R. Write v_l=(a^l−mean_A a^l)_(a∈A), C=4/π². For each 1≤s≤r−1,
```
Pr(N_R≥s) ~ C^s det[⟨v_i,v_j⟩]_(i,j=1)^s · det[M_ij]_(i,j=1)^s / R^(s(s+2)),
M_ij = 1/(i+j+1) if i+j is even, and 0 otherwise.
```
In particular two far probes cost **R^−8**, not the R^−6 one would predict by treating their single-site losses as independent. For A=(0,2,4), the constants at s=1 and s=2 are respectively 32/(3π²) and 4096/(45π⁴). The statement fixes A; it is not a uniform truncation bound when the active labels themselves spread with R.

## Proof

Riemann's calculation makes this a rank-(r−1) projection-determinantal draw of the centered columns q_j. For fixed s, the factorial moment E[binom(N_R,s)] is the sum over unordered far j_1,…,j_s of the squared wedge norms of q_(j_1),…,q_(j_s). Equivalently differentiate the finite column-weight determinant first and then let its truncation grow. Projecting off constants gives the expansion
```
q_j = −sqrt(C) Σ_(l≥1) v_l j^(−l−1).
```
In the wedge, repeated l vanish. The first term comes from the distinct choices 1,…,s and is
```
(−sqrt(C))^s (v_1∧…∧v_s) det[j_b^(−l−1)]_(l,b=1)^s .
```
Put D=s(s+3)/2. After writing j_b=R y_b this term has a factor R^−D. The remaining wedge terms are bounded in norm by O_A,s(R^−D−1 product_b |y_b|^−2): every next admissible total degree is at least D+1; the power series converges absolutely for R>2 max|A|. The leading wedge obeys the same product bound with R^−D. Thus summing the squared error and its cross term over s lattice sites costs O_A,s(R^(s−2D−1)), because the tails of the product of |y_b|^−4 are summable after rescaling. The exponent s−2D equals −s(s+2).

Cauchy–Binet sums the squared leading determinant exactly as a determinant of scalar sums. After factoring R^−(l+1/2) from row and column l, those scalar entries tend to M: the two symmetric tails each have odd-lattice density 1/2, and the odd exponents cancel. The matrix is positive definite as a Gram matrix of distinct inverse powers on |y|>1; the centered power vectors are independent for s≤r−1 by polynomial interpolation at r distinct sites. Thus the leading constant is positive. The s+1 factorial moment, when s<r−1, is smaller by a power R^(−2s−3); since N_R is bounded by r−1, replacing the s factorial moment by Pr(N_R≥s) changes only a lower-order term. The top factorial moment is already the probability.

This is the localization behind the [five-point area contribution](https://github.com/eliottcassidy2000/math/blob/af1d19da524f47fe08e5f94a121e67e3c67623b3/research/gauss-staircase-five-read-quintic-feedback.md). The [sine-kernel cross block](https://github.com/eliottcassidy2000/math/blob/31e5e42042f797bd20766e728fba0c0f916b5434/research/gilbreath-cauchy-fair-cross-sheet-sine-kernel.md) provides the reciprocal columns, while the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) provides a separate analogy for keeping the shared direction before reduction. The result refers to fixed active names in the limiting staircase experiment, not to an adaptive optimum or actual prime adjacency.
