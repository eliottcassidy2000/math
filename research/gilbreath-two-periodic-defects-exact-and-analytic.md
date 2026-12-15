# Two periodic Gilbreath defects: exact buckets and a sharper clean-window ceiling

Use the [flat nonzero residue model and two-window estimate](https://github.com/eliottcassidy2000/math/blob/70e0e6ccefa02d83f19f371b96477949da9539ef/research/gilbreath_sparse_periodic_defects_smoothed_rectangles_20261215.md). Here \(q\ge5\) is prime and there are exactly two minority signs in the \(q\)-period. The following exact algorithm uses \(O(q^3)\) time and \(O(q)\) space. The two-defect residue ceiling is also at most \((1+o(1))q^{7/4}\), improving the constant 6 given by the general scattered-defect estimate at \(b=2\). Neither statement asserts consecutive-prime realization.

## Normal form and exact scan

Rotate and negate so the negative signs are at \(a=\ell-1\) and \(q-1\), with \(1\le\ell\le(q-1)/2\): choose the shorter of the two cyclic separations. All indices in the following formula are ordinary representatives \(0\le j<q\), with arithmetic then reduced in the field:
\[
r_{j+kq}=x+jv+\binom j2-2(j-\ell)_+ + k(2\ell-4j).
\]
The first-period correction is a single hinge. The displacement is \(2\ell-4j\) since the signed period sum is \(-4\) and the first defect contributes \(2\ell\) to initial displacement. The exceptional phase \(j_*=\ell/2\) has no displacement. Replace \(x\) by \(x+vj_*\) and set \(v\) to zero: for every other phase the removed \(v(j-j_*)\) merely translates the zero-block number by the same field element \(-v/(-4)\). The exceptional phase is unchanged. Hence all cyclic zero-free lengths are represented by one seed \(x\) rather than two.

If the exceptional phase is zero, the window has length at most \(q-1\), and another seed gives a longer one by averaging the \(q-1\) zero times over \(q^2\). Otherwise each ordinary phase gives one zero, in block
\[
k_j=-\frac{x+\binom j2-2(j-\ell)_+}{2\ell-4j}.
\]
Record the first and last zero phase in each occupied block. Internal gaps are shorter than \(q\); scan between consecutive occupied blocks, including wrap, and take the largest gap minus one. This combines the [one-defect bucket method](https://github.com/eliottcassidy2000/math/commit/026f46f8c38a79e14340d3296ab8a417903df797) with the split into two quadratic charts. More generally for fixed \(b\), choosing a marked defect at the period end leaves \(O_b(q^{b-1})\) words; the same exceptional-phase elimination and bucket scan give \(O_b(q^{b+1})\).

The [replay](gilbreath-two-periodic-defects-bucket-replay.js) checks the maximizing recurrence window directly, and compares with full word/seed enumeration through \(q=11\). Sample exact ceilings count input residues, not signs:

| \(q\) | Ceiling | \(\ell\) | Seed \(x\) |
|---:|---:|---:|---:|
|23|213|2|6|
|61|816|22|4|
|101|2077|45|38|
|127|2718|25|38|
|251|4814|97|145|
|509|13800|237|500|

## Use the spacing of the degenerate chart

Translate phase by \(j_*\). On each of the two arcs the numerator is a quadratic in \(w=j-j_*\), and the two constant terms differ by \(\ell\ne0\bmod q\). At most one arc is degenerate (zero constant term). Let \(J\) be the number of consecutive complete blocks within a clean window. A nondegenerate arc of length \(m\) satisfies \(mJ\le8 q^{5/2}/(q-1)\) by the triangular rectangle calculation in the linked two-window estimate. If there is such an arc of length at least \(q/2\), this gives \(J=O(\sqrt q)\).

Otherwise the long arc is degenerate, and its complementary nondegenerate arc has \(m<q/2\). The degenerate arc's zero-block labels, after multiplying by \(8=-2C\) and adding a constant, are precisely the consecutive phase labels in that long arc except possibly \(j_*\). Consequently, every clean block label, under the same relabeling, must land in the complementary interval of length \(m\) or on that one exceptional phase. But \(J\) consecutive blocks give a progression of **step eight** on the phase circle, not arbitrary points. The general \(b=2\) estimate gives \(J=O(q^{3/4})\), so this progression lies on an arc of length \(8(J-1)<q/2\) for large \(q\). Its arc and the complementary interval (also shorter than half the circle) intersect in at most one interval. They can therefore share at most \(m/8+1\) progression points, plus the one exceptional phase. Thus \(m\ge8(J-2)\). Combining the two independent bounds gives
\[
J(J-2)\le q^{5/2}/(q-1),
\]
and a packet can add fewer than two partial blocks. This is the stated coefficient-one bound. It relies on the two-defect split and does not cover general sign arrangements.
