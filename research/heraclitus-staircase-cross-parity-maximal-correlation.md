# Linear reads exactly maximize fair staircase cross-sheet correlation

[Weil's exact Walsh channel](https://github.com/eliottcassidy2000/math/blob/347a67b96a72ea16928c7bae27bdd77db43097e8/research/weil-opposite-star-cross-parity-walsh-channel.md) separates the degree blocks and asks which degree controls maximal dependence. At fair binomial time there is an exact answer for **every finite side**, not just a Gaussian limit. This does not identify the clock-bias information or count an actual prime run.

Write C=2B for the cross block of the fair inclusion kernel and H=(C_ij²). Each sheet's signs are independent fair bits. Among all centered unit-variance, possibly nonlinear functions of the two sheets, the maximum absolute correlation is
```
ρ = ||H||_(2→2).
```
It is attained by linear weighted sign sums, using nonnegative top singular vectors. The pure degree-r correlation is at most ρ^r. The same statements hold for named subsets simply by restricting rows and columns; no multi-bit nonlinear function beats a weighted linear sum on the marks that remain. At side 3 the cross entries of H are both 5/16, and ρ=5√2/16.

## The squared-minor domination

For |I|=|J|=r, let H_r(I,J)=det(C_{I,J})². The Walsh channel is orthogonal across degrees, with its r-th block exactly (−1)^r H_r. Suppose H has positive top left and right unit singular vectors x,y; zeros can be handled by first replacing H by the positive majorant H+εJ in choosing these vectors, and sending ε to zero after the bounds. Use product weights x_I=∏_(i∈I)x_i and y_J=∏_(j∈J)y_j. Then
```
Σ_J H_r(I,J)y_J
 = det((C diag(y) C^T)_{I,I})
 ≤ ∏_(i∈I) (Hy)_i
 = ρ^r x_I .
```
The first step is Cauchy–Binet, the second Hadamard's determinant inequality for a positive semidefinite Gram matrix. The same calculation on the transpose gives H_r^T x_•≤ρ^r y_•. Weighted Schur (or termwise Cauchy–Schwarz using x_I,y_J) bounds ||H_r|| by ρ^r. Since C is a contraction from 0≤K≤I, the row and column sums of H are ≤1, so ρ≤1. Degree one realizes the maximum. Strict ||C||<1 at a finite staircase side makes every higher degree strictly suboptimal when ρ>0. We checked the bound numerically for 360 higher-degree blocks of small rectangular random contractions; the proof is the exact inequality above.

The exact rule also survives independent sitewise noise: a sign flip with probability e contributes factor 1−2e, and a flagged erasure with keep probability a contributes √a on the normalized nonconstant basis at that site. For the erased site there is an additional centered function of the flag alone; it is independent of the opposite sheet and contributes no covariance. Take absolute factors t_i,s_j, and replace H by diag(t_i) H diag(s_j). Walsh degree-r now uses squared minors of diag(√t_i) C diag(√s_j), up to removable signs; the same Schur argument applies. This is a statement about maximal correlation, not Bayes error when the target is a named join.

## A smooth bulk read improves the full-size approach to correlation one

A hard bulk interval exhibits a logarithmic count variance. For the full fair staircase, the maximal cross-sheet correlation nevertheless satisfies
```
1−O(1/m) ≤ ρ_m ≤ 1.
```
Fix a nonzero Lipschitz weight f on [0,1] supported inside a compact interior interval and set f_i=f(i/m). Let U and V be its weighted sign sums over the two sheets. Their separate variances are each of order m. By the covariance rule,
```
Var(U+V) = Σ_i [1−Σ_(j opposite) C_ij²] f_i²
             + Σ_(i active,j inactive) C_ij²(f_i−f_j)² .
```
Both terms are bounded uniformly in m. For each i in the support, compare the paired displacements ±r up to a fixed small multiple of m. The [fair Wronskian kernel](https://github.com/eliottcassidy2000/math/blob/31e5e42042f797bd20766e728fba0c0f916b5434/research/gilbreath-cauchy-fair-cross-sheet-sine-kernel.md) gives C_ij²=(4/(π²r²)) times the smooth factor H_0(i/m,j/m) or its transpose, plus an O(1/(mr²)) error in the compact bulk. Here H_0(x,x)=1. At a fixed i the same orientation applies to both ±r, so their first-order differences cancel; the paired second-order contributions sum to O(1/m). The infinite sine tail beyond the paired region is O(1/m), and the infinite odd-displacement row sum equals 1. Therefore the diagonal deficit and the entire squared mass beyond a small fixed bulk radius are both O(1/m), by the contraction's row bound. For the second displayed term, pairs in a slightly larger compact interior have C_ij²≤O(1/r²) and |f_i−f_j|≤O(r/m), contributing O(1) over at most m² pairs. For pairs with one endpoint outside the larger interval and nonzero weight at the other, the same row-tail bound controls the sum by O(1). Now −Cov(U,V)=(Var U+Var V−O(1))/2, so the correlation magnitude is ≥1−O(1/m). Unlike a hard boundary count, this construction smoothly changes the mark near the edges of the weighted bulk region.
