# Split-plane Witt Gram lifts with any number of named marks

[Euler’s split-plane determinant law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cb94d99632358dfebd2b7e611c382c53e1c01f5a/sources/frobenius-witt-rank-deficient-jet-image-split-planes.md) treats two marks. For l≥2 named marks the nonlinear object is a **decomposable alternating matrix**, not one ideal per entry. It still has an exact integral image and sampling law in each marked ball.

Use R=W(k), q=|k|, and let X be the 2×l mark matrix on a symplectic plane. Its contribution to the marked Gram is Ω(X)=a∧b for its two rows, so Ω_(ij)=a_i b_j−a_j b_i. Suppose first that the entire plane vanishes modulo 2^n. The exact Gram image is
```
2^(2n) · { integral alternating matrices of fraction-field rank at most 2 }.
```
Indeed the two-row formula gives this inclusion. Conversely for a nonzero alternating matrix of rank two, select an entry of minimum valuation as skew pivot. It divides all entries; simultaneous elementary row and column operations split off its alternating two-by-two block orthogonally. The residual matrix is zero by the rank condition. The one block is a wedge of two integral rows, and undoing the basis change preserves that fact. This also proves the exact analogous rank≤2r image from a zero ball on a 2r-dimensional symplectic eigenspace, by repeating the skew pivots. For l≥4 even a single plane already has a nonadditive image: e₁∧e₂ and e₃∧e₄ are possible, but their sum has rank four.

**Zero-plane distribution.** For an unscaled uniform pair of rows, the minimum valuation v of the wedge entries is the sum of two independent geometric variables with tails q^(−l r) and q^(−(l−1)r), respectively. Factor out the first row’s exact content, then send its primitive vector to e₁ by a unimodular basis change. The second row stays uniform and independent, and the wedge’s remaining content is the minimum of its last l−1 coordinates. Thus
```
Pr(v=t)=(1−q^(−l))(1−q^(−(l−1))) q^(−(l−1)t) Σ_(i=0)^t q^(−i).
```
At every finite precision above t, conditional on this valuation, all reduced rank-two wedges of that content are equally frequent. The law is basis-invariant and primitive rank-two wedges form one orbit under integral congruence, by the pivot argument. This is a concrete finite-field/Haar law, not an assertion of uniformity across different contents. For l=2 it recovers the determinant content law.

**Nonzero marked ball, even at rank-deficient residue.** If the least mark-entry valuation is u<n, divide the plane matrix by 2^u, set r=n−u, and permute its two rows and named columns for the calculation so that a_1 is a unit (restore their labels afterwards). Use the exact coordinates for j≥2
```
t_j=a_j/a_1,     p_j=a_1 b_j−b_1 a_j.
```
Given the residue ball of depth r, the t_j and p_j range independently and uniformly over their prescribed residue balls. Conditional on a_1,b_1, this is an integral invertible two-variable affine change on each column, with determinant one. The corresponding Gram entries are
```
Ω_(1j)=p_j,        Ω_(ij)=t_i p_j−t_j p_i   (i,j≥2).
```
Multiply the result by 2^(2u) and undo the permutations. This parametrizes the *whole* simultaneous image and law. It does not require a primitive 2×2 minor or a full-rank derivative; a primitive single entry suffices for the chart. The map to the Gram can be redundant, which is why the assertion concerns the pushforward of the indicated independent variables, not uniformity of an arbitrary set of Gram arrays.

**Jets.** For split scalar eigenplanes, the full j-th jet Gram is Σ_i λ_i^j Ω_i with the above images and laws independent in their own marked planes. For h+1≥the number of distinct eigenvalues, the Vandermonde map recovers each sum Ω_λ over the fraction field. Attainability is therefore equivalent to belonging to the corresponding integral per-eigenvalue image **in the same frame**, not just comparing the rank or divisibility of individual jet entries. In a simultaneous zero ball the exact per-eigenvalue check is integrality after division by 2^(2n) and alternating rank at most twice that eigenspace’s plane count. Singular Vandermonde dependence at shorter horizons is still an explicit image/pushforward problem, not an independent-coordinate law. These are local Witt lifts; no global height bound or cross-prime comparison theorem is claimed.
