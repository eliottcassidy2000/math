# Ferrers compression maximizes every Hall–Smith loss layer at fixed degrees

December 10, 2026. Extends the two-star overlap formula to any number of stars. At fixed marked degrees, nesting the neighborhoods into a Ferrers board maximizes the loss **coefficient by coefficient**, hence simultaneously maximizes the free defect and the number of lost carries at every dyadic level. When enough core labels exist, disjoint neighborhoods minimize all of those quantities.

Use the [ambient Hall–Smith basis](tournament_multistar_virtual_core_integral_hall_smith_basis_20261210.md). Keep a spacious untouched reservoir fixed, and work with the other core labels as columns, including any empty columns. For each column \(x\), write \(A_x\) for its set of adjacent marked types. An outside address consists of chosen marked labels \(I\) and a set \(J\) of core columns already reserved by that address. It passes if \(I\) can be matched into the unreserved columns. Let
\[
 P(z)=\sum_{\text{passing }(I,J)} z^{|I|+|J|}.
\]
If the reservoir size is \(s\), the number of surviving slots at cumulative Smith level \(2^j\) is \([z^{r-2j}](1+z)^{s-1}P(z)\); at \(j=0\) interpret the decrease from the complete polynomial as the number of new free slots. Thus it suffices to compare the coefficients of \(P\), not just the total count.

## The two-column compression inequality

Replace two column neighborhoods \(A,B\) by \(A\cup B,A\cap B\). This preserves every marked vertex's degree. Fix \(I\), and fix all reservations on columns other than the two changed ones. Compare the possible reservations of the pair by the number (0, 1, or 2) of those columns reserved, so the paired tests have the same weight in \(P\).

* **Both available.** A matching after compression can be read before compression: a row assigned to the intersection fits either old column, and a row assigned to the union fits at least one; if both columns are used, give the intersection row the other one. Thus success cannot be created by compression.
* **Neither available.** Nothing changes.
* **Exactly one available.** Let \(Q\) be the other free columns. If \(I\) matches into \(Q\), both one-column tests always pass. Otherwise the successes using one available column with neighborhood \(A'\) are exactly the conditions \(A'\cap T\ne\varnothing\), where \(T=\{v\in I:I\setminus\{v\}\text{ matches into }Q\}\). This includes \(T=\varnothing\) when even a one-column repair is impossible. The number of successes with \(A,B\) is at least the number with \(A\cup B,A\cap B\), by the elementary coverage inequality for intersections with \(T\).

Thus compression decreases \(P\) coefficientwise. Multiplication by the reservoir polynomial and extraction of any degree retains the inequality.

## Extremal configurations and a direct Ferrers readout

While two column sets are incomparable apply compression. The integer potential \(\sum_x|A_x|^2\) strictly increases by \(2|A\setminus B|\,|B\setminus A|\), so the process terminates. The terminal column sets are nested. After relabeling rows by their degrees and columns by depth, this is the unique Ferrers contact board with the given row degrees: a row of degree \(d_i\) meets the initial \(d_i\) columns. Therefore it minimizes every coefficient of \(P\) and maximizes each lost Smith layer. The test in this model is explicit: with selected rows ordered \(d_{i_1}\le\cdots\le d_{i_t}\), the surviving nested neighborhoods admit an injection iff
\[
 d_{i_\ell}-|J\cap[1,d_{i_\ell}]|\ge\ell\qquad(1\le\ell\le t).
\]
Necessity is Hall applied to the first \(\ell\) selected rows; sufficiency follows by greedily assigning them in that order.

If the number of outside core columns is at least the sum of the row degrees, a nonempty column of multiplicity at least two implies an empty column exists. Split the shared column into two disjoint nonempty pieces using the empty one. This is the reverse of the preceding compression and hence increases \(P\) coefficientwise. Repeating until every occupied column has one mark gives disjoint neighborhoods, showing their simultaneous minimum-loss property. This last extremal direction requires enough columns; the Ferrers maximum does not.

The argument counts all reservations rather than freezing one marked coordinate, so it accommodates overlapping Hall constraints that no individual star detects. It is a structural reason that the Ferrers geometry is extremal here, not just a visual analogy.
