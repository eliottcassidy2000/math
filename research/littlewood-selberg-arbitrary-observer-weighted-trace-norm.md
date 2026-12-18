# The exact weighted trace-norm budget for arbitrary Gram observers

This completes the optimization for nontransitive observers in the [multi-register Gram note](https://github.com/eliottcassidy2000/math/blob/a52258489483637dd67edd1ee45ce29c7b7de699/research/hardy-selberg-multiple-tournament-gram-trace-norm.md). Let A be a finite, nonzero real skew observer matrix on q registers. In each register the vectors are orthonormal. Across registers i,j prescribe the skew cross block ε A_ij S, for nonzero fixed real skew S, with the symmetric cross part free. The exact ceiling is
```
ε_max = 1 / ( ||S|| · max_{d_i≥0, Σd_i=1} || sqrt(D) A sqrt(D) ||_* ),   D=diag(d_i).
```
The subscript star is the sum of singular values. This is a finite positive-semidefinite completion result, not an interpolation claim.

## Proof of sharpness

The compression in the linked note reduces the problem to a real symmetric B with diagonal 1 and B≽± i ε||S|| A. Define t_* as the least t for which some real symmetric X has diagonal at most t and X≽iA. Conjugation automatically gives X≽−iA. A diagonal deficit can always be filled by adding a nonnegative diagonal matrix, so ε_max=1/(||S|| t_*).

The upper-closed convex set K of diagonal vectors dominating diag X for some feasible X is closed: for a bounded converging sequence of such vectors, the feasible matrices have bounded diagonals and X≽0 (the average of X≽±iA), hence bounded entries. Taking a convergent subsequence proves closedness. We have t_*·1 on the boundary of K because smaller diagonal constants lie outside. A supporting functional has nonnegative weights d_i since K is upper closed, and we normalize their sum to 1. It follows that
```
t_* = max_{d_i≥0, Σd_i=1} inf_{real X≽iA} tr(DX).
```
For D>0, conjugate by sqrt(D) and diagonalize the Hermitian i sqrt(D) A sqrt(D). A matrix above both signs must have weighted trace at least the sum of their absolute eigenvalues. Real X attaining that trace comes from the absolute-value matrix of the Hermitian operator, which is real because it is sqrt(−(sqrt(D) A sqrt(D))²). For D with zeros the lower inequality still follows by compression. For the reverse, replace D by D+δI. The optimal X for D+δI is positive semidefinite, so its smaller D-cost is at most its (D+δI)-cost. Let δ tend to zero and use continuity of the trace norm. This proves the formula, including boundary weights.

## Two consequences

**A hub need not cost any more than one edge.** For a weighted directed star, the scaled skew matrix has rank two and trace norm 2 sqrt(d_hub Σ_leaf d_i A_{hub,i}²). Its maximum is the largest edge weight in absolute value, attained by putting weight 1/2 on each end of a largest edge. A complete directed bipartite observer with constant edge weight likewise has maximum exactly that weight: only the two total shore weights enter. A matching or bipartite conclusion here does not extend to general orientation signs.

**The most expensive complete observers are spectrally flat, when they exist.** If all off-diagonal |A_ij|=1, then the squared Frobenius norm after scaling is 1−Σd_i²≤1−1/q. With r=2 floor(q/2), Cauchy–Schwarz gives t_*≤sqrt(r(1−1/q)). Equality forces both uniform weights and r equal nonzero singular values. Conversely these conditions give equality at the uniform weighting. For q odd this is exactly the sign-switching class of a doubly regular tournament, by the [skew flatness criterion](https://github.com/eliottcassidy2000/math/blob/d41d99156db952e0763f971f352337d9a1e3f29d/research/littlewood-selberg-tournament-gram-sharp-cross-signal.md); for q even it is exactly a skew conference observer. For a vertex-transitive observer, the earlier trace-norm criterion gives the uniform weight optimum even without flatness.

The interpretation differs from the two-register worst-signal result: transitivity maximizes the skew *operator* norm of the signal, whereas the most expensive complete *observer* maximizes a weighted *trace* norm. The observer and the signal are distinct registers of the calculation.
