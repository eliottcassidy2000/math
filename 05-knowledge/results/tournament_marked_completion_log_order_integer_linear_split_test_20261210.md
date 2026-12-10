# Fixed-population marked completion in polynomial bit time

December 10, 2026. [The bounded-skeleton Hall certificate](harmonic_bounded_deficit_tournament_fixed_mark_completion_cut_certificate_20261210.md) can avoid enumerating antipodal splits when the comparison kernel is nonzero between every two occupied rays. For fixed masks, a fixed induced marked pattern, and a fixed deficit cap, the decision at prescribed **ray totals** then takes time polynomial in their bit length, not polynomial in the expanded order. The completion reduces to finitely many fixed-dimensional integer linear tests. The hypothesis permits zero coefficients within a ray, as always; it excludes zero coefficients between occupied distinct rays.

## Opposite imbalances factor at the skeleton

Fix a signed objective and odd order \(n\). A paid arc is an orientation opposite its maximizing comparison sign; it has a positive constant cost from the finite coefficient list. As in the Hall certificate, freeze the marks and both endpoints of all paid arcs. For an input deficit bounded by a constant, only a bounded number of vertices are frozen. Enumerate their full colors (including antipodal signs) and arrows, retaining the required induced pattern. The ray ceiling depends only on the input totals, not on their antipodal splits, so the exact prescribed score is checked by subtracting the frozen paid costs. There is no need to enumerate splits for that check.

For occupied ray \(i\), denote its total by \(x_i\), its unknown plus-minus excess by \(e_i\), and its preferred signed comparison matrix by \(S\). Relative to the orientation that always takes its preferred sign, a frozen vertex \(v\) on ray \(i\) has a known external skew correction \(c_v\) from the paid comparisons. An ordinary vertex has correction zero. The external skew row sum of a vertex \(v\) of sign \(\sigma_v\) is exactly
\[
 \sigma_v(Se)_i+c_v.
\]
Set \(C_i=\sum_{\text{frozen }v\text{ on }i}c_v\). Internal arcs cancel in the total row sum of the ray. Hence in every regular completion
\[
 \boxed{e_i(Se)_i=-C_i.}
\]
The right hand side is an integer determined by the bounded skeleton.

If \(C_i\ne0\), enumerate its signed divisor pairs and fix both \(e_i\) and \((Se)_i\). If \(C_i=0\), choose a branch \(e_i=0\) or \((Se)_i=0\). Together with \(e_i\equiv x_i\bmod2\), \(|e_i|\le x_i\), and the available counts for the frozen signs, this is a constant finite bank of linear systems. The factorization is what replaces a scan over \(O(n)\) possible splits at each ray.

## The Hall constraints are linear on every branch

There are no free arcs across distinct occupied rays: the nonvanishing hypothesis forces them except for the already frozen paid comparisons. The free subproblem therefore separates by ray. A vertex on ray \(i\) requires internal outdegree
\[
 \frac{x_i-1-\sigma_v(Se)_i-c_v}{2}.
\]
Subtract its already fixed internal outarcs if it is frozen. Treat frozen vertices as singleton classes.

* In a branch where \(e_i\) is fixed, the two ordinary color classes have fixed sizes and each class has a common desired outdegree affine in the variables \(e\).
* In a branch with \((Se)_i=0\) and \(e_i\) unfixed, the ordinary plus and minus vertices have exactly the same desired outdegree and the same free neighbors. Merge them. Their merged size is fixed, since the total ray size and the frozen count are given.

Thus **all free class sizes are fixed** on each branch, and all demands are affine. The demand checks and the Hall inequalities on unions of full classes are now linear, not quadratic, in \(e\). The endpoint reduction is exact: for a subset containing \(s_j\) members of class \(j\), the difference between total tail demand and the number of induced free edges is separately concave in the \(s_j\); its minimum occurs at a union of whole classes. This is the earlier Hall argument applied after the sign classes have been chosen or merged. If the test passes, the prescribed outdegrees can be realized by an integral orientation of the free graph; the merged ordinary vertices can then be assigned the plus/minus labels in the counts certified by \(e\).

For fixed masks and deficit bound there are a constant number of branches and variables. All coefficients have bit length controlled polynomially by that of the input ray totals. [Lenstra's fixed-dimensional integer programming theorem](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf) therefore gives polynomial bit time. This is a decision and compressed certificate bound, not a claim that all \(n(n-1)/2\) explicit arcs can be printed in that time. One can keep the witness as the skeleton, the sign counts, and the constant-size integer flow assigning numbers of tails between free classes; near-equal cyclic row/column allocations as in the [square circulation lift](tournament_square_mask_circulation_exact_range_regular_tournaments_20261210.md) turn that flow into an expanded orientation if wanted.

For comparison objectives with zero cross-ray coefficients, the simple factorization no longer closes within each ray: free arcs can pay interray degree imbalance. The bounded Hall test still applies there, but the bit-time split elimination proved here does not automatically extend.
