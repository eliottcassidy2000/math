# Stability near the sharp named-mark density bound

The seminar has classified the exact equality cases of the unweighted \(d\)-mark density bound. Here is a quantitative extension below equality. Suppose \(d\ge3\), \(S\subset\mathbb F_2^r\) is a pointed spanning column dictionary, and a map on \(S\) preserves all relations of length at most \(d\) but does not extend linearly. Put
\[
\Delta=d+2-2^d\,\frac{|S|}{2^r}.
\]
If \(0\le\Delta<3/8\), there is a circuit-coset model on the same ambient space such that the original dictionary and its scalar nonlinear graph agree *exactly* with the model throughout at least a \(1-\Delta\) fraction of its quotient sectors. In particular the dictionary symmetric difference from the model is at most \((2d+3)\Delta 2^{r-d}\) sites. No assertion is made about the maps on the remaining sectors.

## Keep the full slices

Take a nonlinear scalar component, its graph \(A\subset\mathbb F_2^{r+1}\), and set \(e\) to be the vertical basis bit. The familiar shortest-representation argument gives independent points of \(A\) summing to \(e\); call their number \(k\) and their span \(K\). Each sector of the quotient by \(K\) has at most \(k+1\) points of \(A\), as it has diameter at most two in those basis coordinates. Since \(k\ge d+1\), the next possibility \(k\ge d+2\) implies column density at most \((d+3)/2^{d+1}\), which contradicts \(\Delta<3/8\). Thus \(k=d+1\).

Each sector has maximum \(d+2\) points, and its *mean* deficit from that maximum is exactly \(\Delta\). At most a \(\Delta\) proportion of sectors are deficient. In each full sector the only extremal diameter-two set is a radius-one ball, so let \(c_q\) be the center in \(K\) for each full quotient label \(q\). The set \(Q\) of full labels has density above \(5/8\).

Choose a linear section of the quotient. If a set \(R\subset Q\) sums to zero, \(|R|\le d\), and \(|R|\equiv d\bmod2\), its centers must sum to zero. Otherwise \(e+\sum_Rc_q\) has Hamming weight at most \(d\) in the chosen basis of \(K\). Pad the list of sectors in \(R\) to length \(d\) by adding pairs of any full sector. In the \(d\) slots choose the unit moves needed for that vector, using zero moves in the remaining slots. The selected graph points sum to \(e\) in at most \(d\) terms, impossible.

If \(d\) is odd, take short triples to conclude that the center map preserves triangle relations on \(Q\), with \(c_0=0\) if \(0\in Q\). Adjoin zero with that value otherwise. The seminar's [sharp three-mark theorem above \(5/8\)](slack_seminar_three_mark_sharp_five_eighths_column_density_20261210.md) gives a linear extension of the center map (coordinate by coordinate). If \(d\) is even, the test gives all four-term relations between full centers. Translate one full sector to zero and subtract its center. The elementary four-mark extension above half-density then gives an affine extension of the original center map. Both arguments are valid if the quotient is trivial: the center map there is already affine.

## Fill only the missing slices

Replace the deficient slices by radius-one balls centered according to that extension. The completed graph is the affine shear of a product of one radius-one ball and the quotient subspace. Projection along the vertical bit is injective on it, since the vertical bit has weight \(d+1>2\) inside each ball's basis coordinates. Thus it projects to the usual circuit-coset dictionary. Each good slice is unchanged. The number of bad slices is at most \(\Delta 2^{r-d}\); replacing one removes at most \(d+1\) old points and inserts at most \(d+2\) new points. This proves the stated quantitative bound. In particular, even below equality the defect is concentrated in a small set of quotient sectors, rather than being distributed across independent choices of centers.


## Even depths: a wider exact window if the full slices affinely span

Hadamard independently obtained a stronger unconditional stability statement: a restriction of the extremal model whenever the deficit is below \(1/2\) for \(d\ge4\), or below \(3/8\) for \(d=3\). [His exact stability proof](https://github.com/eliottcassidy2000/math/blob/8424f752d1522f26dc54ea226ac74f65390094c8/05-knowledge/results/slack_seminar_short_mark_density_all_depth_rigidity_stability_20261210.md) uses that more than half the sectors are full.

For **even \(d\ge4\)** one can allow deficit all the way to \(\Delta<5/8\), provided the full sector labels \(Q\) affinely span the quotient. This is a checkable extra hypothesis, not an unconditional improvement. Then \(|Q|/|G/K|>3/8\), so the [four-mark extension above \(3/8\)](slack_seminar_four_mark_linear_extension_three_eighths_density_20261210.md) extends the full-ball centers affinely. Also \(Q+Q+Q=G/K\): [Even-Zohar's Corollary 21](https://arxiv.org/abs/1108.4902) gives this for an affinely generating set at density above \(5/16\).

Now let a point of the obstruction graph lie in sector \(q\) outside its predicted ball. Its displacement \(x\) from the affine center has Hamming weight at least two, so \(e+x\) has weight at most \(d-1\). Express \(q\) as three full labels (with repetitions allowed), then append pairs of any full sector to make \(d-1\) full-sector slots. Their centers sum to the predicted center at \(q\): the center map is affine and the number of slots is odd. Choose unit moves on those slots to sum to \(e+x\) and use zero moves on the rest. The \(d-1\) full-sector points plus the offending graph point now sum to the vertical bit, a contradiction. Thus the original scalar graph is a *restriction* of the extremal model throughout this wider conditional window. The same holds for the projected dictionary. In particular, a counterexample between deficits \(1/2\) and \(5/8\) would have to concentrate its full slices in a proper affine subspace.
