# Sharp simultaneous prime budgets for integer polynomial evaluation

An elementary control model for the [single-determinant stage of the December Dedekind ERH manuscript](https://github.com/openai/math/blob/main/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex). It does not reproduce the paper's tensor excess estimate.

Let L be a finite coordinatewise downward-closed subset of N^d, with N=|L|. For any N integer nodes x_i, evaluate the monomials X^α, α∈L, to obtain a square matrix V. For α∈L put d_α=∏_j α_j!. Fix p and sort the numbers v_p(d_α) into a_1≤…≤a_N. The Smith valuations b_1≤…≤b_N of V obey b_i≥a_i for each i (allow b_i=∞ for zero diagonal entries). The single choice of nodes x_α=α attains equality for **all i and all primes simultaneously**. A translated copy of L does too.

**Proof.** Replace each monomial by the product of falling factorials, a triangular unimodular column operation by downward closure. The new matrix is B diag(d_α) with integral B_{i,α}=∏_j binom(x_{ij},α_j). Over Z_p the cokernel of B diag(d_α) surjects onto the cokernel of diag(d_α): equivalently, transpose first so that the image of diag(d_α) Bᵗ is contained in the image of diag(d_α). For each k the layers p^{k−1}M/p^k M preserve the surjection, giving #{i:b_i≥k}≥#{i:a_i≥k}. For x_β=β the matrix B is unit lower triangular under a linear extension of the coordinatewise order, so all bounds are equalities. Under simultaneous integer translation, expand the shifted monomials by the binomial theorem; downward closure again gives a unimodular triangular transformation. □

For d=1 with nodes x_0<⋯<x_M, the local excess beyond the sharp factorial baseline has a second exact description. Write c_{p^r}(a) for residue occupancy and let q=p^r. Write M+1=qk+s with 0≤s<q. Then
```
v_p(det V) − Σ_{j=0}^M v_p(j!)
  = Σ_{r≥1} [Σ_{a mod q} binom(c_q(a),2) − q binom(k,2) − sk].
```
Indeed the determinant is the product of pair differences and each pair pays once per level at which it still collides. Convexity of binom(c,2) says the baseline at that level is attained exactly when occupancies differ by at most one. Consecutive nodes attain every baseline. The same quantities are the exact global budget, because their weighted prime sum is
```
log |det V| − log(∏_{j=0}^M j!)
  = Σ_{i<j} log((x_j−x_i)/(j−i)).
```
Equality at every prime thus forces consecutive nodes in one dimension. This is an exact finite-place/archimedean comparison without positing an absolute Frobenius. It identifies which valuation is already forced by the ordinary chart and which comes from a real collision surplus. A fixed determinant still does not supply the selective prime weights or excess-per-output bound used in the full Stepanov tensor argument.
