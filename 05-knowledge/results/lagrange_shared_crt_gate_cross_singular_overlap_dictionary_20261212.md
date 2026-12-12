# Shared CRT gates: all cross-covariance singular coefficients from overlaps

**Proved.** For [the shared-gcd compression](https://app.slack.com/archives/C0CR5PHT4LR/p1797047224831329), let α,β be the mass of each residue on the two sides, indexed by D marks. Set A=∑α, B=∑β, c_i=α_iβ_i, and C=diag(√α)(D I−11ᵀ)diag(√β). The r-th elementary symmetric polynomial of the squared singular values is
$$
e_r(s(C)^2)=D^{2r-2}\left[(D-r)^2 e_r(c)+
\sum_{|K|=r-1}\left(\prod_{k\in K}c_k\right)
\sum_{\substack{i,j\notin K\\i\ne j}}\alpha_i\beta_j\right]
$$
for 1≤r≤D. Only coincident sets of marks, or sets differing by one mark on each side, contribute. Thus not just the norm but the entire singular spectrum has an exact nonnegative overlap dictionary, retaining the sign of the incompatible term before taking minors.

## Which minors survive

Write the row and column index sets of a minor as I,J. After factoring out the square-root masses, its entries form a partial diagonal of D's minus an all-ones matrix. If |I∩J|<r−1 its rank is less than r. For I=J the bare determinant is D^(r−1)(D−r) by the one constant direction. For |I∩J|=r−1, arrange the two unmatched indices last; subtract the unmatched row from every shared row. The determinant is, up to sign, −D^(r−1). Squaring and summing these minors gives the formula by Cauchy–Binet.

In particular the squared Hilbert–Schmidt norm is AB+D(D−2)∑c. If k marks are shared, the rank is k+1 if each side also has a private mark, and k otherwise, except that full shared support has rank D−1. For k<D the shared minor of order k is nonzero, and the next order needs private indices on both sides. With k=D the only kernel direction comes from D I−11ᵀ. The formulas include empty supports and D=1.

A second exact form computes the whole generating determinant at a chosen t using only O(D) scalar operations. Let b_i=√β_i, v_i=α_i b_i, R=I+tD²diag(c), and G=[b,v]ᵀR⁻¹[b,v]. Then
$$
\det(I+tC^{\mathsf T}C)=\left(\prod_i(1+tD^2c_i)\right)
\left[1+t(A G_{00}-2D G_{01})-t^2D^2\det G\right].
$$
Expand CᵀC as D²diag(c)+A bbᵀ−D(bvᵀ+vbᵀ) and apply the rank-two determinant identity; at apparent poles use the polynomial extension. This also makes the complete spectrum explicit when multiple masses are zero.

## One shared mark can lower the norm

Assume D≥3 and exactly one shared residue. For fixed positive totals A,B, the norm has the sharp minimum √[(D−1)AB/D] over such profiles (both sides have private mass at the minimizer). To see this, divide C by √(AB) and write a,b for the respective proportions at the shared mark. Compress the private directions, as they are each rank one. The squared norm is at least each individual row or column norm squared. The private row and column have squared norms 1−a and 1−b (use zero if absent); the shared row has squared norm a[1+D(D−2)b]. If either a or b is at most 1/D, the corresponding private read gives the lower bound. Otherwise the shared row exceeds it. At a=b=1/D put the remaining masses at distinct residues. In shared/private coordinates the normalized 2×2 matrix has diagonal entries ±(D−1)/D and equal off-diagonal entries −√(D−1)/D. The two singular values both equal √[(D−1)/D]. Thus with the same A,B a single carefully weighted shared mark actually has smaller norm than completely disjoint support, whose norm is √(AB).

## Exact replay

For D=1,…,4 and every pair of vectors with coordinates 0,1,2, compare the overlap formula to sums of principal minors of the integer board diag(β)(D I−11ᵀ)diag(α)(D I−11ᵀ), whose characteristic determinant agrees by cyclic permutation. All 28,602 coefficients and 7,380 ranks agree. The theorem concerns a fixed cross gcd only; it does not bound the full covariance when the internal gcd boards vary, nor settle [Erdős #25](https://www.erdosproblems.com/25).
