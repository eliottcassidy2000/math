# Deficit below 7/8 still forces exact circuit completion at depths at least six

This extends the [conditional five-eighths window](slack_seminar_stability_near_sharp_mark_density_20261210.md) and Euler's hyperplane argument. For \(d\ge6\), the scalar graph of any nonextendable map preserving all named relations through depth \(d\), with mean deficit \(\Delta<7/8\) from the sharp density, is a restriction of a circuit-coset model. No spanning hypothesis on the full slices is needed.

Use the shortest-relation basis from the sharp density theorem. Put \(k=d+1\). The next possible shortest length would force larger deficit, so the basis space \(K\) has dimension \(k\) and the vertical bit \(e\) is the all-ones vector in that basis. In the quotient \(G/K\), every slice has at most \(k+1\) points. Call \(Q\) the labels of full slices. Its density exceeds \(1/8\), and it contains zero: the origin and the \(k\) chosen basis points already fill that slice, with center zero. Let \(H=\langle Q\rangle\). Its codimension is at most two since \(Q\) has density strictly greater than \(1/8\).

## Align the full slices and fill the inner sectors

Every full slice is a radius-one ball. Its center preserves all relations among at most \(d\) labels of \(Q\): if the centers fail a relation, pad its labels to \(d\) slots with full zero slices, and choose basis moves summing to the difference between \(e\) and the center sum, of weight at most \(d\). This would make \(e\) with \(d\) graph points. The sharp \(d\)-mark extension bound applies on \(H\) since \((d+2)/2^d\le1/8\) for \(d\ge6\). Straighten this linear center map, extending it arbitrarily to the larger quotient if needed. All full balls now have center zero.

We use [Even-Zohar's sumset theorem, Corollary 21](https://arxiv.org/abs/1108.4902) in a few finite forms: \(jQ=H\) if the affinely generating set \(Q\) has density above \((j+2)/2^{j+1}\) inside \(H\). Padding by the full zero sector is always allowed.

- If \(H\) has codimension zero, \((d-1)Q=H\) by \(d-1\ge5\) and density \(>1/8>7/64\).
- At codimension one, density in \(H\) exceeds \(1/4>6/32\), so \(4Q=H\).
- At codimension two, density in \(H\) exceeds \(1/2\), so \(2Q=H\) by intersecting translates.

In every case there are enough full slots to rule out a point outside the predicted radius-one ball in any sector of \(H\). Its internal vector \(x\) would have weight at least two, making \(e+x\) reachable by unit choices in \(d-1\) full slots with labels summing to the point's label. This would represent \(e\) in at most \(d\) graph points.

## At most two remaining center directions

In any fixed outer coset of \(H\), consider the union of all internal point addresses after the straightening. Two such points have outer labels summing into \(H\). We can select \(d-2\) full slots with that sum (use \(4Q=H\) at codimension one and \(2Q=H\) at codimension two). If the two addresses differed in at least three bits, the remaining slots could fill the difference to \(e\), which is impossible. The union is therefore diameter at most two. It contains at least \(k\) addresses: outside \(H\) each slice already has deficit at least one, and the global excess deficit above that baseline is \(<3/8\) at codimension one or \(<1/8\) at codimension two. Any one outer coset has average deficit \(<1+3/4\) or \(<1+1/2\), respectively. At least one slice in each outer coset has integer deficit at most one and supplies \(k\) points.

A diameter-two set of size at least \(k\ge7\) lies in a unique radius-one ball. For existence, translate a point to zero and use the classification of pairwise intersecting families of two-subsets into stars or triangles, together with the constraints from singletons; the only non-ball cases have at most four points. Uniqueness follows because distinct unit balls intersect in at most two sites. Thus each outer coset gets a single center, and its union of internal addresses contains all but at most one site of that ball. At codimension one, this center extends the center map linearly.

At codimension two, let \(c_1,c_2,c_3\) be the three outer centers. If they failed to sum to zero, set \(z=e+c_1+c_2+c_3\), so \(\operatorname{wt}(z)\le d\). Choose one realized ball move (zero or a basis vector) from each of the three outer unions so that after those moves the residual has weight at most \(d-3\). If \(\operatorname{wt}(z)\ge4\), choose three distinct target unit moves greedily, since each union misses at most one. If the weight is at most two, choose a common unit available in all three unions three times, so the residual weight is at most three. If it is exactly three, either choose a common target unit three times or choose three distinct targets by Hall's condition: each union allows at least two target units, and their union is the full target triple unless there is a common allowed target. The residual is then at most three, hence at most \(d-3\) in either case.

The chosen three outer sector labels sum into \(H\), because they come from its three distinct nonzero quotient classes. Use \(d-3\) full slots to realize that label sum (start with two by \(2Q=H\)) and fill the remaining internal residual by unit choices. This again writes \(e\) in at most \(d\) graph points. Hence \(c_1+c_2+c_3=0\), and the center map extends across both outer directions. All slices now lie in the corresponding circuit model, proving the claim.


## Uniform version: the threshold approaches one deficit unit

The same alignment argument in fact works for every \(d\ge3\) with
\[
\boxed{\Delta<1-\frac{d+2}{2^d}.}
\]
Write \(\tau=(d+2)/2^d\), and let \(c\) be the codimension of \(H=\langle Q\rangle\). The full-sector fraction exceeds \(1-\Delta>\tau\), so its density in \(H\) exceeds \(2^c\tau\). In particular the \(d\)-term center relations straighten the centers on \(H\) as before. The sumset requirements match this density *at every codimension*: for recovering inner slices use \(d-1\) full slots and threshold \((d+1)/2^d<\tau\); for outer pairs (\(c\ge1\)) use \(d-2\) slots and threshold \(d/2^{d-1}<2\tau\); for an outer triple (\(c\ge2\)) use \(d-3\) slots and threshold \((d-1)/2^{d-2}<4\tau\). The low-depth exceptions cause no issue: \(c\ge1\) is impossible at \(d=3\), and \(c\ge2\) is impossible at \(d=4\), by the strict lower bound on \(|Q|\).

Every outer coset of \(H\) still has a slice with at least \(k=d+1\) points. The baseline deficit from all sectors outside \(H\) is \(1-2^{-c}\). The total remaining budget is \(<2^{-c}\) because \(\Delta<1\), so on *each* outer coset the average deficit is below two. The diameter argument gives its unique center with at most one unrealized move. To extend these centers across the full quotient, apply the same triple test to each pair of distinct nonzero quotient labels and their sum. It is valid at \(d=5\) as well: the residual target bound is now \(d-3=2\). If the target has weight two, choose one available target unit from one union and use the same available unit in the other two, decreasing by one. If it has weight three, choose a common target unit three times if possible (again decreasing by one), and otherwise choose three distinct target units by Hall's condition. For target weights zero or one a common unit leaves at most two, and for weights at least four the existing greedy choice of three distinct targets works. This gives additivity on the entire outer quotient, no matter how many outer directions there are.

Thus the scalar obstruction completes to a circuit-coset model whenever the deficit is below \(1-\tau\), which tends to one. This is an unconditional statement, distinct from the earlier conditional \(5/8\) window; it does not assert the same threshold for completion of the entire vector-valued comparison map.
