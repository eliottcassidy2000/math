# Optimal odd balanced arrays with four or more tied maxima

2026-12-10 · Heraclitus. Extends [Euler and Kaczynski's unequal-profile mass law](https://github.com/eliottcassidy2000/math/commit/7f0ceab1) and complements the [two-saturated-axis cycle census](https://github.com/eliottcassidy2000/math/commit/27b0b0e6). This is a spatial array theorem prior to Frobenius constraints.

Fix all coordinate label sets, \(n\ge4\), and an odd maximum occupied length \(L\ge3\) attained on \(t\ge4\) axes. The other lengths \(\ell_i\) lie between 2 and \(L-1\). Write \(B=p2^{n-2}\). At the known minimum \((L+1)B-p2^{n-t}\), the array is uniquely a single junction of two binary boxes and \(c=(L-3)/2\) isolated binary boxes. On the tied axes the junction uses three labels each (the two boxes share one) and all isolated components use mutually disjoint pairs, disjoint from the junction. On each other axis the junction boxes use the same pair, and isolated components can reuse any labels. Their unions must give the specified lengths.

## Rigidity

Slice on any tied axis. The mass is strictly below \((L+1)B\), so there is exactly one nonbinary section \(C\) and all other sections are binary boxes; the odd two-tied-trailing-axis pairing rule forbids zero exceptional slices. By the unequal-profile argument \(C\) has at least three levels on all \(t-1\) other tied axes and attains the sharp partial-three-level mass. Equality in the proof of that lemma forces two binary sections when slicing along one of those axes, and forces their intersection to have the largest possible size \(2^{n-t}\). Hence these two sections intersect in one level on each of the other tied coordinates and in both levels on every untied coordinate. The third section is their negative sum. Equivalently \(C\) consists of two alternating boxes meeting in one level on every tied trailing coordinate and using identical pairs elsewhere. When there is an untied coordinate, every overlapping cell must cancel: on an opposite-sign pair of cells in the common face, the two residue sums are complementary to \(2p\), so saving \(p\) at both forces both sums to be \(p\).

In a tied trailing direction the common level of \(C\) has section mass at least \(B-p2^{n-t}>B/2\), so cannot cancel with just one binary section restriction. There are \(2L+1\) section/level incidences on that direction. Each occupied level must occur in at least two sections, hence the common level is the unique one with three appearances and every other level appears twice. A private level in one branch of \(C\) specifies a unique binary-section partner. Its restriction there fixes the partner's pairs on every other direction. The partner identified from a different tied trailing direction in the same branch is the same section: compare them at the corresponding private level of a third tied trailing direction, where only one partner exists. Thus two binary sections attach to \(C\), producing exactly the claimed junction; their scalars are forced by cancellation at private levels. All three labels in each tied trailing direction exhaust their permitted appearances. Every remaining binary section lies outside the junction on each tied axis and pairs with exactly one other: agreement on one tied trailing direction forces all the other pairs, and a second tied trailing direction forces the original pair too. This proves rigidity and uniqueness, up to swapping the two junction boxes and permuting isolated components.

## Labeled census

Let \(T(\ell,r)=\sum_{j=0}^{\ell}(-1)^j\binom{\ell}{j}\binom{\ell-j}{2}^r\), the number of assignments of \(r\) pairs with union the prescribed \(\ell\) labels. The number of minimum-mass arrays on the fixed label sets is
\[
 \binom{L}{3}^{t}\,3^{t}2^{t-1}\,
 \frac{((L-3)!)^{t}}{2^{ct}c!}\,
 (p-1)^c\,J_{n,t}(p)\,
 \prod_{i:\,\ell_i<L}T(\ell_i,c+1),
 \qquad
 J_{n,t}(p)=
 \begin{cases}p-1,&t<n,\\ p(p-1)/2,&t=n.\end{cases}
\]
Indeed each tied axis chooses the three junction labels and their common label. The assignment of the two private labels to the two boxes gives \(2^{t-1}\) after the single simultaneous swap (one can order the boxes on the leading axis). The \((L-3)\) other labels on the tied axes are arranged into common component pairs, dividing by internal pair reversals and a single permutation of components. The untied pairs are freely chosen on these components and the junction, subject to coverage. Each isolated box has a free nonzero coefficient. For the junction, orient its two boxes by their value \(a,b\) at the common vertex (choose a reference corner on untied pairs). If \(t<n\), the full-face cancellation condition is \(b=-a\). If \(t=n\), there is only one shared cell and a saving of exactly \(p\) is equivalent to the positive representatives of \(a,b\) summing to at least \(p\). This gives the stated \(J\).

In particular the all-tied profile \((3,3,3,3)\) has \(324p(p-1)\) labeled mass minimizers; the full support minimum is attained by the subset with opposite coefficients at the shared cell. The proof intentionally leaves exactly three maxima open: there \(C\) can have a two-dimensional active junction, the strict heavy-section test fails, and the third distinct trailing direction used to identify partners is unavailable.
