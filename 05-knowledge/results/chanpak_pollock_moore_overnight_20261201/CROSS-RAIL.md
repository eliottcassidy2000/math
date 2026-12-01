# Exact common heights on the four-state rail

The [23/49 switch family](../chanpak_7_23_49_four_state_20261201/README.md) has an upper sheet \(H=6\cdot2^k+1\). Use the earlier [common normalization](../pollock_chanpak_literal_parity_cube_20261126/README.md), \(H=2N+1\), to put path counts and tetrahedral sums on the same scale. For every \(m\ge2\) let \(t=2^{m-2}\), \(s=4t=2^m\), \(k=3m\).

Then **two consecutive integers** \(N=3s^3\), \(N+1=3s^3+1\) are both sums of five positive tetrahedral numbers and both correspond to actual tournament counts. The respective index lists are
\[
 (7t,7t,6t,5t-1,5t+1),\qquad (2s,2s,s-1,s+1,2).
\]
For the first list the sum of cubes minus the sum of indices is \(1152t^3\): opposite offsets at slope 5 contribute \(30t\), exactly the sum of the five indices. For the second list use \(F(s-1)+F(s+1)=2F(s)+s\) with \(F(x)=(x^3-x)/6\). All indices are at least two. The lower tournament count \(6s^3+1\) is the unswitched marked gadget. The higher \(6s^3+3\) is the ordered join of a directed triangle and a transitive order with one back arc whose path count is \(2s^3+1=2^{3m+1}+1\). Such a board is obtained by reversing the edge between first and last in an ordered chain of \(3m+3\) vertices: each interior vertex has two possible runs in paths using the back arc, and one path avoids it.

On this subfamily the first count \(6\cdot8^m+1\) attains each positive exact 7-adic valuation infinitely often, by the earlier one-residue-per-power argument. Thus even restricting to exact Pollock representations of both successive heights preserves that full 7-adic selector. The two exhibited Pollock lists do not obey the fixed-moment conditions and the pair of tournament witnesses need not be linked by a flip. In particular this does **not** repair the lower sheet \(6\cdot2^k-1\) of the original +2 switch. That would require representing \(3s^3-1\) with the correct companion moments, not simply moving a congruence class.
