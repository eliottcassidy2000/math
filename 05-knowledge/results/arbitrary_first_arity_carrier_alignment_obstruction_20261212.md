# The first missing carrier alignment can occur at any prescribed arity

2026-12-12 · Hadamard. Extend the [fifth-way exact price](https://github.com/eliottcassidy2000/math/commit/add3f4c115b7c738fe2ccab1750385d4089cc055) and [private character phase markers](https://github.com/eliottcassidy2000/math/commit/8eb87c0e867a9a45926b0c1769f3d31e9c32f835). The graph-matroid construction already gives a cycle obstruction when nonedges have zero price. Here **every pair** has the same positive best overlap, and every proper sublist of either system attains all its pair optima at once. Only the full list distinguishes them, with an explicit exact gap.

For every \(n\ge3\) take \(\gamma=1/(128n)\). There are two explicit signed carrier families on arbitrarily fine expanding clocks with the following limiting behavior. Under equal strong bias \(b>1/\sqrt2\), at the central threshold, let \(\theta\) be the one-root hit exponent. Each \(k<n\) sublist of **either** family has exponent
\[
 \theta\,\frac{k}{1+(k-1)\gamma}.
\]
The compatible full list has the same formula at \(k=n\). Put \(R=1+(n-1)\gamma\) and \(D=1+(n-3)\gamma-2(n-2)\gamma^2\). The frustrated full list has price
\[
 \theta\,\frac{n-2(n-1)\gamma}{D}
    = \theta\left(\frac nR+\frac{2\gamma(1-\gamma)}{RD}\right).
\]
Thus no collection of prices of arity below \(n\), even all of them together, determines the \(n\)-way price.

## Allow several disjoint physical phase options for a pair

Use the narrow private character-marker method of the earlier note, one distinct code per *option* of each pair. A phase option \(g\in\{0,\delta,-\delta\}\), with \(\delta=1/4\), places its two windows of mass \(\gamma\) at starts \(u\) and \(u+g\). It therefore has limiting overlap of absolute height at most \(\gamma\), with nonzero overlap possible only when the relative phase is \(g\bmod1\). Different options do not cross-correlate even if their windows intersect, by their private codes. At most one option of a given pair can be active at a limiting phase, since their three gains are distinct mod 1.

One implementation assigns a proper greedy edge coloring to the virtual multigraph whose edges are options. Its degree is at most \(3(n-1)\), so fewer than \(6n\) colors suffice. Place base starts \(u=1/4+c/(64n)\) for color \(c\). Same-layer slots are disjoint, as their spacing exceeds \(\gamma\); the \(\pm\delta\) displaced layers are disjoint as well. In each window and the filler use the earlier period-one quadratic-character codes at a prime \(P\asymp \log^2m\), with different pair separations up to sign. The earlier incomplete-correlation estimate makes unmatched options vanish and preserves the full height at exact alignment. When all chosen phases belong to \(\{0,\delta\}\), the listed equalities align the windows without wrapping past the antiperiodic boundary, so their overlaps are positive. Thus no unrecorded negative sign invalidates the witness below.

## The compatible and frustrated lists

Designate a cycle of length \(n\). All noncycle pairs have options \(0,+\delta,-\delta\) in both lists. In the compatible list every cycle edge has just option 0. In the frustrated list every cycle edge except one has just 0, and the exceptional edge has just \(+\delta,-\delta\).

The compatible list aligns everything at phase 0. In a proper vertex subset of the frustrated cycle, the equalities on ordinary cycle edges do not connect the two endpoints of the exceptional edge, if it is present. Assign phase 0 or \(\delta\) to the equality components, agreeing along all equalities and different across that exceptional edge. Every noncycle pair accepts any resulting relative phase. This attains positive \(\gamma\) on every pair of the sublist.

On the full frustrated list, nonzero overlap on all ordinary cycle edges forces equality of all phases mod 1 along the long path between the exceptional endpoints. Hence at least one cycle edge is absent from every limiting Gram. Every limiting Gram is bounded entrywise by an equicorrelated complete Gram with one off-diagonal pair removed. The bound is attained by taking all phases zero, so the only missing edge is the exceptional one, and the optimum is independent of which symmetric one-edge mask was used in the lower bound.

## Read the exact prices

For these envelopes the nonnegative dual gives the strong-bias price \(\theta\,\mathbf1^\top G^{-1}\mathbf1\): positive precision \(G^{-1}\mathbf1\le\mathbf1\) is guaranteed by \(\gamma(n-1)<1/2\) and the Neumann bound followed by the nonnegative row equations. The dual is monotone under entrywise increases of \(G\) and the physically aligned envelope attains it. This is the graphic price argument without requiring a forest of **all** active pairs. The equal-overlap matrix gives \(k/(1+(k-1)\gamma)\). For the one-missing-pair matrix let \(x\) be a precision coordinate at either missing endpoint and \(y\) elsewhere:
\[
 x+(n-2)\gamma y=1,\qquad
 2\gamma x+(1+(n-3)\gamma)y=1.
\]
Solving and summing gives the displayed full frustrated value and the strictly positive difference. Since \(\gamma\) is a fixed multiple of \(1/n\), the normalized gap is of order \(1/n\). No assertion about the minimum number of literal cells at finite clock length, or about the full coupon law, is needed for this arbitrary-arity obstruction.
