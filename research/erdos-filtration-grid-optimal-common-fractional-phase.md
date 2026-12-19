# Moving the common fractional phase removes the odd-grid extra seam

Let k>=2, and require each cell of the uniform k×k joint grid to carry k^-2 mass. Select sums (j+alpha)/k with a single common 0<alpha<1. At least k distinct thresholds are needed, since each covers at most two adjacent cell diagonals (and the 2k-1 cell diagonals must all be met). The complete classification for exactly k thresholds is:

* for even k, alpha=1/2 is the only possible common phase;
* for odd k=2m+1>=3, alpha=m/k and (m+1)/k are the only possible common phases.

Thus optimizing the common phase attains the universal lower bound k, including odd grids, even when competitors may use completely unrelated phases. The k+1 bound for odd grids is specific to [Hadamard's half-bin question](https://github.com/eliottcassidy2000/math/blob/4dcf3376d7b63c27edb70453ee25026f84b5abaa/research/hadamard-full-half-bin-filtration-minimum-seams.md).

## Proof

Use the lower fractions X_ij of the original cell mass as in Hadamard's transport description. Their row and column sums must all be k alpha, and each cell forces X=1 if only its lower threshold is selected, X=0 if only its upper threshold is selected, and permits X in [0,1] otherwise. To see sufficiency directly, distribute the desired mass constantly along the relevant reflection segment. In each row, all lower segments cover the same subinterval of fractional row coordinates of length alpha, and upper segments cover its complement, so the row sum restores uniformity on both intervals. The column verification is identical.

The path on threshold indices 0 through 2k-1 must be covered. A k-cover chooses one endpoint of each of the disjoint edges {2i,2i+1}. Covering the edges between those forces all initial right choices to precede all remaining left choices. Thus the possible selections consist of odds through 2a-1 and evens from 2a onward, for some 0<=a<=k. For 0<a<k the only free diagonal is d=2a-1, an odd index. Before it, the forced lower fractions are 1 on odd diagonals and 0 on even ones; after it the pattern is reversed. The endpoints a=0,k have no free diagonal.

If k is even and a row misses the free diagonal, its k forced entries alternate and sum to k/2, so alpha=1/2. If every row meets the free diagonal, then d=k-1. The first and last rows have k/2-1 forced ones each, while row 1 (indexing from zero) has k/2 forced ones. Their allowed budgets intersect at k/2 only. These counts hold also for k=2 by using the two rows: row zero then has zero forced ones and row one has one forced one (so the same intersection follows). Choosing all even thresholds attains alpha=1/2.

If k is odd, the free diagonal cannot be d=k-1 because k-1 is even. When |d-(k-1)|>=2 at least two consecutive rows miss the free diagonal on one side; their forced budgets alternate between m and m+1, so no common phase works. If there is no free diagonal the same alternating obstruction holds. Thus d=k-2 or d=k. For d=k-2, the single row missing d is the last: its k alternating forced entries start at the even diagonal k-1 on the right side, so it has m+1 forced ones. Every other row has m forced ones and one free entry. One can verify the m count in the first row and then shift: each shifted row removes and adds forced entries of the same value because the shift from first to last diagonal crosses the phase reversal and k is odd. By column symmetry, filling the free diagonal with 1 gives every row and column sum m+1. Reflecting both coordinate axes interchanges lower and upper and takes d to 2k-2-d; this gives d=k at alpha=m/k. The constructions use only the stated k selected sums.

This is a finite transport law, not a statement about comparison across primes.
