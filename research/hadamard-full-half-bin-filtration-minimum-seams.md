# Exact parity cost for full half-bin recovery

With uniform marginals and all cell masses fixed at 1/k² in the equal k×k grid, require that the total law land on selected sums of the form (j+1/2)/k, 0≤j<2k. The exact minimum number of selected thresholds is k if k is even and k+1 if k is odd. This differs from maximizing mass at just the [two central seams](https://github.com/eliottcassidy2000/absolute-shtuka/blob/636f3765426453eb517a4896d4f4cbf245d9fb35/research/nemenyi-sum-filtration-half-bin-two-seam-frontier.md).

In the (i,j) cell the lower seam index is d=i+j and the upper one is d+1. For any common fractional phase 0<α<1, the reflected fractional coordinates lie in [0,α] for the lower and [α,1] for the upper. In units of cell mass the lower fraction X_ij has row and column sums kα, lives in [0,1], and is forced to 0 when the lower threshold is missing and to 1 when the upper is missing. Both missing is impossible. These conditions suffice by putting constant density on each prescribed reflection segment, since the row and column sums restore uniform densities pointwise. The total seam masses are obtained by adding the X diagonal to the neighboring (1−X) diagonal and dividing by k².

Now α=1/2. Each edge {d,d+1} of a 2k-vertex path must be covered, so at least k thresholds are required. For even k the even-indexed thresholds give a checkerboard with exactly k/2 lower cells in every row and column.

A cover of size k must choose one vertex per consecutive paired edge {2i,2i+1}. The unpaired edges forbid a left choice followed by a right choice. Thus all right choices precede all left choices; there is at most one doubly chosen edge, at an odd d. For odd k every row has a half-integral budget, hence each needs a free cell. One free diagonal can meet all rows only at d=k−1, which is even. This excludes size k.

For odd k≥3, choose 0, the odds 1 through k, and the evens k+1 through 2k−2. This selects k+1 thresholds. The free cells are (0,0) and i+j=k, with one per row and column. Each row has (k−1)/2 forced lower cells: row zero has that many odds; shifting the row removes d=i and adds d=i+k, either both free or both with the same forced value. Column symmetry gives the same counts. Set every free entry to 1/2. For k=1 simply select both thresholds.

All smaller covers were ruled out independently by exact integer flow through k=9, where the minima were 2,2,4,4,6,6,8,8,10. This result is for common half-bin phase, not arbitrary thresholds or cross-prime descent.
