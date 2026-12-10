# Compact two-contact Borsuk: one witness absorbs the missing anchor

**Theorem.** Let \(d\ge4\). Suppose \(X\subset\mathbb R^d\) has diameter one, contains the \(d\) vertices of a unit regular \((d-1)\)-simplex, and every point of \(X\) is at distance one from at least \(d-2\) of these anchors. Then \(X\) has a partition into \(d+1\) sets of diameter strictly less than one. The anchors need not be isolated. In \(d=4\), this closes the compact tetrahedral two-contact case, with no apex or mass restriction. It does not prove [unrestricted four-dimensional Borsuk](https://conjectures.io/problems/borsuk-borsuk-conjecture-four).

**Stability corollary.** For each fixed \(d\ge4\) there is an \(\varepsilon_d>0\) such that the conclusion holds with diameters at most \(1-\varepsilon_d\) if the \(d\) anchors in a diameter-one set merely have pairwise distances at least \(1-\varepsilon_d\), and each point is within distance at least \(1-\varepsilon_d\) of at least \(d-2\) anchors. This is a nonconstructive uniform constant.

## Frame and strict inequalities

Close the set; the diameter and all exact contact conditions persist. Write \(\delta_i(x)=1-|x-v_i|^2\), \(s=\sum_i\delta_i(x)\), and \(z\) for signed height above the anchor hyperplane, with \(\epsilon,t,w\) for another point. All deficits are in \([0,1]\), and at most two are positive. The [finite palette proof](https://github.com/eliottcassidy2000/math/commit/b37e75023489e056a0dd0dadb02c9f514b77c1ed) gives the identities
\[
 |x-y|^2-1=(s-1)(t-1)/d-\delta\cdot\epsilon-2zw,\qquad
 z^2=(d+1-2s+s^2)/(2d)-\|\delta\|^2/2 .
\]
Call a point high if \(s>1\), low if \(s\le1\). A nonanchor singleton support has \(s<1\), since \(\delta_i=1\) holds only at \(v_i\). A nonanchor of zero height is high: for \(s<1\) the second identity bounds \(z^2\) below by \((1-s)(d+1+(d-1)s)/(2d)\), and for \(s=1\) it equals the product of the two deficits.

On a strict sign, any two lows are strictly closer than one, and every low is strictly closer than one to every high on that sign. For lows of mass below one, use the height bound above; if a mass equals one, use the strict height term and the nonpositive mass term (zero for two lows in this boundary case). On a weak sign, two nonanchors sharing a positive deficit index are strictly closer than one. In the high-high case use \(\delta\cdot\epsilon\ge(s-1)(t-1)\), since both positive coordinates of a high point are at least its mass minus one. When exactly one mass equals one, the shared deficit makes the inequality strict even if the high point has zero height. For low mass below one against high mass, the mass term is negative. These facts also follow directly from the preceding identities. Opposite strict signs cannot carry disjoint low supports. Thus at least one strict sign has at most one singleton-support site. Opposite strict signs also cannot carry disjoint supports if both masses are at least one.

## Absorb one anchor before cutting out the others

Suppose both strict signs have high points. Orient so the minus sign has at most one singleton site and select a strict minus high point \(a\) of support \(\{i,j\}\); choose \(j\) not equal to a minus singleton site. Write \(z_a<0\), \(s_a>1\). The two plus colors are:
* An unanchored color, for low points and for high points with \(\delta_i\ge\delta_j\).
* The color of anchor \(v_j\), for high points with \(\delta_j\ge\delta_i\).

Use either color when both are available. Every strict plus point of mass at least one has a positive deficit at \(i\) or \(j\), by the distance constraint to \(a\).

Here is the uniform anchor absorption. For \(x\) in the second plus color, including mass one if desired, compare \(x\) to \(a\) by the distance identity to get
\[
  2|z_xz_a|\le\delta(x)\cdot\delta(a)\le s_a\delta_j(x).
\]
The nonnegative mass term was dropped, not bounded independently. Also \(0\le s_x-1\le\delta_j(x)\) by two-sparsity and the upper bound of one on each deficit. Hence for **any** \(y\in X\), of either sign,
\[
 |x-y|^2-1
 \le \delta_j(x)\left[-\delta_j(y)
                   +\frac{s_a}{|z_a|}|z_y|
                   +\frac{(s_y-1)_+}{d}\right].
\]
The bracket is \(-1\) at \(v_j\). By continuity choose a closed anchor neighborhood \(N_j=X\cap\overline B(v_j,r_j)\), \(0<r_j<1/4\), on which the bracket is, say, at most \(-1/2\). This choice does not depend on the cutoffs at any other anchor or on a lower bound for \(\delta_j(x)\). Every point of \(N_j\) is strictly compatible with every such plus point, even one approaching another anchor with vanishing \(\delta_j\). The neighborhood itself has diameter at most \(2r_j<1\).

For every \(k\ne j\), let \(B_k\) be the compact set of points of weak minus sign, at distance at least \(r_j\) from \(v_j\), for which \(\delta_k=\max_{\ell\ne j}\delta_\ell\). The assigned deficit is positive there: no strict minus singleton is at \(j\), zero-height nonanchors are high, and the only exceptional anchor \(v_j\) has been removed. The sets \(B_k\) have diameter less than one, since nonanchor pairs share the site and the only anchor a set can contain is its own. Moreover \(m_k=\max_{B_k}|y-v_k|<1\). Choose \(0<r_k<\min(1/4,1-m_k)\). Then every member of \(N_k=X\cap\overline B(v_k,r_k)\) is strictly compatible with \(B_k\), by the triangle inequality. This is where choosing \(r_j\) first matters.

## Close the sign boundary

Let \(Y=X\setminus\bigcup_k B(v_k,r_k)\), with open balls removed; \(Y\) is compact and has no anchors. For \(\eta\ge0\), let \(C_k(\eta)\), \(k\ne j\), be the points of \(Y\) with \(z\le\eta\) and \(\delta_k=\max_{\ell\ne j}\delta_\ell\). These sets are closed, decrease to \(C_k(0)\) as \(\eta\downarrow0\), and \(C_k(0)\subset B_k\). For sufficiently small \(\eta>0\), each \(N_k\cup C_k(\eta)\) has diameter strictly below one. Otherwise a sequence of failing pairs for \(\eta\downarrow0\) would have a limit at distance at least one in \(N_k\cup C_k(0)\), contradicting the strict bound there. Use a single such \(\eta\) for the finitely many \(k\).

The remainder with \(z\ge\eta\) is covered by the two plus colors on \(Y\), using closed tests \(s\le1\) for the low unanchored part and \(s\ge1\) for both high parts. Each part is compact. The unanchored color has all pair distances strictly below one by the low and common-site inequalities. The anchored plus color with \(N_j\) has all pair distances strictly below one by the absorption inequality and the common-site inequality. Thus the \(d-1\) minus colors and two plus colors are a compact cover with strict diameter gaps. Resolve overlaps in any fixed order to obtain a partition.

## Degenerate palette cases

If a strict sign has no high points, use it as the one unanchored color. On the other weak sign use the largest-deficit rule with all \(d\) sites. If no mass-zero point exists, each closed site class has a positive deficit at its own anchor and can absorb a small closed neighborhood by the triangle inequality, just as \(B_k\) above. Trim those open anchor balls from the low-only sign. Its remainder is compact: a sequence of low points can reach the zero-height plane only at an anchor. It has diameter strictly below one by the low-low inequality.

If there is a mass-zero point \(a\), orient its height positively with \(Z=\sqrt{(d+1)/(2d)}\). The distance constraint to \(a\) makes every point of mass at most \(1/2\) have positive height (zero mass is only this apex). This is a compact cap of diameter below one by the low-low inequality, which also applies with mass zero. Use all \(d\) largest-deficit colors on the closed region \(s\ge1/2\). For same-sign pairs, dot product at least \(st/4\ge st/d\) suffices because \(s+t\ge1\); equality on \(s=t=1/2\) is overcome by the strictly positive height product. If one height is zero it is high and the mass sum is strictly larger than one. For an opposite-sign pair with the negative point of mass \(t\), the apex constraint is \(2Z|w|\le(t-1)/d\), so \(t>1\). Since \(|z|\le Z\), the squared distance is at most \(1+s(t-1)/d-st/d=1-s/d\). Thus these compact classes also have strict gaps.

## Stability and scope

If no uniform positive constant works, for each integer \(n\) take a diameter-one counterexample with the relaxed contacts at level \(1-1/n\) that has no \(d+1\) cover by diameters at most \(1-1/n\). Close each and translate its first anchor to the origin. All sets lie in the closed unit ball. By compactness of its Hausdorff hyperspace, pass to a subsequence of sets converging to a compact set \(X\), with separately convergent labeled anchors. The limiting anchors form a unit regular simplex. Every point of \(X\) has at least \(d-2\) exact contacts, by choosing approximating points and a subsequence on which the finite set of contacting labels is fixed. Apply the theorem to \(X\) and take the common positive gap of its compact cover. The small closed neighborhoods of these pieces cover all sufficiently close sets and still have diameters bounded by one minus half that gap. This contradicts the chosen sequence.

The essential step is not finite graph compactness. It is anchoring one class through a *single fixed opposite-sign comparison* before demanding uniform margins on the others. The next missing step for unrestricted Borsuk is a geometric reduction from arbitrary diameter-one configurations, which need not admit even approximately such an anchored contact frame.

## Archival transfers

* [March near-transitive monodromy and the full odd-cycle conflict graph](https://github.com/eliottcassidy2000/math/commit/432196fef94b195e6fd296f9d24aa8a08acbd4e4) cautioned that a truncated local conflict list is not a proof of a global cover. Here every potentially dangerous anchored pair is controlled by one common test, not by an enumeration of finitely many nonanchor pairs.
* [May's sixteen-runner dyadic endpoint ledger](https://github.com/eliottcassidy2000/math/commit/ab1b80d589ad76c6b823f865b7cf8144fc012181) distinguished exact local protection from global cyclic debt. The transfer is to eliminate one anchor-radius dependency analytically, before setting any other cutoffs. The runner arithmetic itself does not transfer.
* [October's spherical glued-chessboard audit](https://github.com/eliottcassidy2000/math/commit/59762d8f38a09c9c13ee3aa5eb6dd79bb8ca6427) separated folded adjacency from true metric claims. Here the closed diameter cover, not just a proper coloring of exact diameter edges, is the proof object.

The motivating geometry is the seminar's tetrahedral sign palette and its accumulating-anchor question. The contemporaneous sharp pentagon cuts and integral weight readout also suggested keeping the shared charge in one inequality before optimizing, rather than choosing each local cutoff independently.
