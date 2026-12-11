# Complete Smith order spectrum for a star of commuting shears

[Shannon's rank-two spectrum](https://github.com/eliottcassidy2000/math/commit/25d6b109369146accee0e2ccc8024b7929de8ea2) extends to arbitrary rank when every shear has the same source coordinate and distinct sinks are allowed. The row defects can be tuned independently; the Smith list is a joint minimum over the independently tunable defects.

Use coordinates \(0,1,\ldots,d-1\) over a DVR. Take any fixed multiset of one-step diagonal factors, with \(a_i\) losses on coordinate \(i\), and any fixed multiset of shears \(I+c h^t E_{i0}\) for \(i>0\), \(c\) a unit and \(t\ge0\). Let \(\tau_i\) be the smallest shear valuation for row \(i\) (\(\infty\) if none), and set \(b_i=\min(a_i,a_0)\). In any order the product is a diagonal \(h^{a_i}\) plus its off-diagonal source column with entry \(w_i\) in row \(i>0\). Set \(x_i=\min(v(w_i),b_i)\). Then the exact simultaneous range is the integer box
\[
 \min(\tau_i,b_i)\le x_i\le b_i,\qquad i=1,\ldots,d-1 .
\]
For a given box point write \(D_k\) for the sum of the \(k\) smallest diagonal losses among all \(a_j\). The first \(k\) Smith exponents sum to
\[
 s_k=\min\!\left(D_k,\ \min_{i>0}\left[x_i+
   \text{sum of the }k-1\text{ smallest }a_j\text{ with }j\notin\{0,i\}\right]\right)
 \quad (1\le k<d),
\]
and \(s_d=\sum_i a_i\). The full spectrum consists exactly of the successive differences from these box points. No independence of the resulting Smith exponents is claimed.

Indeed all products of two off-diagonal shear entries vanish even with diagonals inserted between them. Thus each shear in row \(i\) contributes its coefficient times \(h\) to the power “its valuation plus coordinate-\(i\) losses before it plus coordinate-0 losses after it.” This gives the lower box bound. To attain any box point, choose a minimal-valuation shear for each interior requested coordinate \(x_i<b_i\). Put all other shears before all diagonals, rendering their terms of valuation at least \(a_0\). Put all coordinate-\(i>0\) diagonals last. Insert each distinguished shear at the cut among the coordinate-0 diagonals with exactly \(x_i-\tau_i\) of those losses after it. These cuts are simultaneously available and independent, including when two shears want the same cut. The unique low term in each chosen row cannot cancel. A box boundary \(x_i=b_i\) needs no distinguished shear.

A nonzero minor either is diagonal or uses exactly one of the \(w_i\), with the remaining diagonal indices excluding \(0\) and \(i\). Each such minor has exactly one determinant monomial. Capping \(v(w_i)\) at \(b_i\) does not change the minimum, since using the smaller of the two excluded diagonal entries instead gives a diagonal minor of that capped valuation. This proves the formula and its converse. With one sink this recovers the two-dimensional interval. With two successive shears \(E_{i0},E_{ji}\) this proof does not apply: a two-step product can enter the same minor and the independence of cuts is no longer guaranteed.
