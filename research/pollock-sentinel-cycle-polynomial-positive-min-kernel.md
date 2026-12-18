# The uniform Ferrers sentinel has a Gram determinant cycle polynomial

Start with the uniform sentinel orientation s→A, B→s in the [marked Ferrers cycle enumerator](https://github.com/eliottcassidy2000/math/blob/e51f7e7214fe2f527d2c5c776ef5336c6c734192/research/pollock-seven-slot-seams-and-sentinel-cycle-enumerator.md). Order the nested A-rows by inclusion, let their lengths be h_1≤...≤h_a, and let X be their A-by-B incidence matrix. If c_r counts unrooted directed cycles of length 2r+1, with c_0=1 by convention, then

    sum c_r t^r = det(I+t XXᵀ) = det(I+t XᵀX).

In particular the cycle polynomial has only negative real roots, and c_r/binom(d,r) is log-concave, where d is the number of distinct nonempty rows (the degree of the polynomial). All c_r for 0≤r≤d are positive. This is the symmetric Gram counterpart of the ordered nilpotent transfer. It gives the same count after reversible exchange of the two marked shores (transpose incidence, reversing all arcs and exchanging the shore roles).

## Why a principal minor counts actual simple cycles

The Gram kernel is (XXᵀ)_ij=min(h_i,h_j). Select r named rows whose sorted lengths are k_1,...,k_r. The principal minor is k_1(k_2−k_1)...(k_r−k_(r−1)): factor the selected min kernel by the triangular cumulative-sum matrix and the diagonal of successive gaps. This also handles repeats and empty rows. The product counts cycles: leave s for the largest selected row, choose a column in its difference from the next row, then take that next row, continue downward, and choose the last column in the smallest row before returning to s. The differences are disjoint, so no column repeats. Conversely an alternating directed cycle through s requires the rows to decrease strictly; every choice is counted once. Summing principal minors proves the first determinant. For the second, the nonzero eigenvalues of XXᵀ and XᵀX agree. Positive eigenvalues give the root and positivity assertions, and Newton's inequalities give the normalized log-concavity.

The determinant is also a square-minor sum: c_r=sum_(|I|=|J|=r) det(X[I,J])² by Cauchy–Binet. Each square submatrix of a Ferrers incidence matrix has determinant 0 or ±1. Ordering the selected rows and replacing each with its difference from the preceding row gives rows with mutually disjoint supports. The square determinant is nonzero exactly when each support has size one. Hence a cycle corresponds to a pair of equally sized physical index sets, with no alternating overcount. This is a direct matrix-multiplication dictionary in the spirit of the [named Petersen comparison](https://github.com/eliottcassidy2000/math/blob/92a1c8ff7a5a76b8b5808ae2072ba98bf4dac71b/research/nine-clock-joint-petersen-deletion-divisor-cycle.md).

## The first two counts do not determine the seven-slot test

On shores 3 by 4, compare sorted row lengths (1,3,4) and (2,2,4). Both have eight triangles and eight pentagons. Their cycle polynomials are respectively

    1 + 8t + 8t² + 2t³,
    1 + 8t + 8t².

Thus the first two cycle counts agree exactly even while one board passes the seven-slot test and the other fails. Sorted row lengths (1,5) and (2,4) on shores 2 by 5 give the same entire polynomial 1+6t+4t², although the boards are different. So even the full cycle spectrum does not recover the actual tile arrangement. The useful statistic here is an exact determinant that retains enough to count cycles, not a faithful reconstruction. This is a modular majority-bank model, not an integer-height estimate.
