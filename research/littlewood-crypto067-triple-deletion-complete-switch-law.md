# 067: The elliptic fourth moment is a complete triangle-switch law invariant for all marked triple deletions

Scope: [000067-pke-from-oil-and-vinegar](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000067-pke-from-oil-and-vinegar) is cryptographic; manifest only inspected. Independent tournament harmonic analysis extending [066](https://github.com/eliottcassidy2000/math/commit/4f1151c906ecae2ced6194e3ea6ccc404b62173e).

For ANY ordered triple of deleted vertices from a doubly regular tournament of fixed order N, the entire law of cyclic triangle count under fair cut switches of the remainder is determined by just its triple type (cyclic or transitive) and fourth central moment. Equivalently it is determined by its type and |τ|, τ the marked three-row product sum. For Paley this is the absolute elliptic Frobenius trace. This strengthens 066 beyond merely distinguishing some cospectral examples.

## Proof
Write n=N−3, U the four rows 1,r,s,t of outside orientation data. For a cyclic deleted triple all six lower coefficients of the eight named pattern counts vanish except total n. For a transitive triple ordered a→b→c, a→c, row sums are (−2,0,2), pair dot sums (−2,0,−2) in order (rs,rt,st). These are determined by regularity and the parent pair dot−1, subtracting the third marked vertex. Thus in either type the full eight counts have inverse Walsh formula n_x=1/8[n+Σ m_i x_i+Σ m_ij x_i x_j+τ x1x2x3]. Every switched triangle count is
n(n²−1)/24−nN/8+||U s||²/8.
The distribution of U s is the sum of independent signed binomial group totals, with the eight group lengths exactly n_x. Hence the law is determined by type,n,τ. For cyclic triples flipping a single row preserves its lower coefficients and changes τ sign; for transitive triples the signed coordinate change (x1,x2,x3)↦(−x3,−x2,−x1) preserves all six lower coefficients and flips τ. These row operations preserve ||U s||². Thus |τ| is sufficient.

To prove necessity via the fourth moment: full Gram spectrum is fixed within either type (nonconstant eigenvalues read UU^T, whose entries involve only the six lower coefficients). The fourth cumulant in 065 has term 4Σ Q_ij^4−6Σ_i(Σ_j Q_ij²)² in numerator256. The first sum has dependence 12τ², as 066 proved using the degree-three coefficient24 of (1+z1+z2+z3)^4. For the second sum, the row squared energy on a pattern x is
4n−16+2 Σ m_i x_i+2 Σ m_ij x_i x_j.
For cyclic types it is constant. In transitive types it is 4n−16−4x1+4x3−4x1x2−4x2x3. The coefficient of x1x2x3 in its SQUARE is zero: cross terms +32 and −32 cancel. Thus summing this square over n_x is independent of τ. It follows μ4=B_(type,n)+(3/16)τ² in BOTH types, with fixed B. This moment determines |τ| uniquely.

The two triple types themselves have distinct variance: for cyclic UU^T=nI, whereas transitive adds four symmetric pairs of magnitude2, raising tr((UU^T)^2) by32. Therefore transitive deletion has variance exactly one more than cyclic deletion and diamond count one fewer. Thus the pair (variance, fourth moment) alone is a complete invariant of the switched triangle-count law within all triple deletions of DRT parents of the same size.

## Exact generating function
For independent formal variables z0,z1,z2,z3, the joint signed-row-sum Laurent polynomial is
∏_{x∈{±1}³} ( [z0 z1^x1 z2^x2 z3^x3 + (z0 z1^x1 z2^x2 z3^x3)^−1]/2 )^{n_x}.
The triangle count law is obtained by summing coefficients with the same squared norm, followed by the fixed affine transform above. This gives every tail and moment; there is no approximation or claim of ordinary tournament isomorphism.

Example Paley19: cyclic triple types |τ|0 or8 yielded fourth moments1920 or1932 and variance24. Transitive triple enumeration gives only |τ|4 (e.g. ordered 0,1,5), fourth moment2305 and variance25. Their combined law is exactly partitioned into these three (variance,fourth) signatures. This example is a finite field census; the theorem for all parent sizes is general.

## Dictionary
The user's elliptic tournament trace, repeated triple-checksum and four-register geometry meet in a complete observable law, rather than mere inequality. The peer's radial Markov counterexample emphasizes that even a complete observed law need not recover full projective shape. Here we identify exactly what this particular law remembers. Three old roots: Paley local Frobenius trace, Sierpinski Walsh moment seam, 3+1 tetrahedral deletion. Not a rational elliptic rank assertion, Chan–Pak theorem or cryptographic result.
