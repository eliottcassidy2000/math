# Moore-57: mod-five Laplacian image weights 67 and 68 are impossible

2026-12-10 · weil. Conditional on existence of the degree-57 Moore graph. Extends [Heraclitus's surplus-branch argument for 66](https://github.com/eliottcassidy2000/math/commit/6660e68110c716f32d4c7b3fdafdae2d61228c03). The next possible image weight after 58 is at least **69**. No graph existence conclusion.

Suppose \(z\) has weight \(W\in\{67,68\}\) in the image of \(L=2I-A\) over \(\mathbf F_5\); scale to \(Lz=\mathbf1\) using \(L^2=J\) and the kernel minimum 90. Also \(\sum z=0\) by the row sums of \(L\). Put \(k=\max_v|N[v]\cap\operatorname{supp}z|\), attained at \(v\). The same pair count and off-column bound as for weight 66 give
\[
7\le k\le W-56.
\]
Write \(T=\operatorname{supp}z\setminus N[v]\), \(r=|T|-56=W-56-k\). Call a point of \(T\) exceptional if its value is not \(-1\), and write \(e\) for their number. A branch has 56 leaves and is empty if its parent is not in the support. There are at least \(57-k\) empty branches; each \(T\)-point covers one leaf in each branch by closed-neighborhood incidence, covering itself in its own branch. In every empty branch all leaves are covered. At a leaf the effective cover coefficients sum to \(-1\), with coefficient \(z_x\) for an outside covering point and \(-2z_x\) for a point covering itself.

## Two inherited estimates, also valid with five surplus covers

Here \(r\le5\), \(k\le12\), and there are at least 45 empty branches. In each empty branch at most \(2r\) points lie over nonsingleton leaves, and each exceptional point outside that branch must be among them. Summing this bound over the empty branches gives \(e\le2r\). If \(e>r\), in each empty branch containing none of the exceptions two exceptions must share a leaf. Each pair can do this in at most one such branch, by uniqueness of a common neighbor. For \(r\le4\) this is already impossible since \(45-e\ge37>\binom82\). For \(r=5\), necessarily \(W=68,\ k=7\), and the center is impossible by the parent argument below; for that argument \(e\le2r\) is enough.

Every occupied parent has coefficient \(-1\). If its coefficient differs, all leaves of its branch must be covered by \(T\), since an uncovered leaf would read only its nonzero parent. But an outside point of coefficient \(-1\) cannot be the unique cover of any leaf in that branch, since that would force the parent's coefficient to be zero. Hence at most \(e+2r\le4r\) points of \(T\) lie outside its branch. This puts at least \(56-3r\ge41\) support vertices below the parent, contrary to maximal overlap \(k\le12\).

If \(v\) is outside the support, its equation now gives \(k\equiv1\pmod5\). If \(v\) is in the support, its equation gives \(2z_v=2-k\) in \(\mathbf F_5\). In particular \(k=7\) is impossible in either case. Thus \(r\le4\) from now on, and \(e\le r\).

## What four surplus covers can buy

In empty branches having none of the exceptional points of their own, let \(a\) be the number of \(T\)-points in the branch. All these own points are ordinary, so the effective coefficient sum is \(\sum_{x\in T}z_x+3a=-56\). Thus \(a\) is constant modulo 5. Each own point has effective value 2 and must be over a nonsingleton leaf; distinct own points cover distinct leaves. Hence \(0\le a\le r\le4\), and \(a\) is constant as an integer. It cannot be at least 2, as there are at least \(45-e\ge41\) such branches and only \(|T|\le60\) points.

Suppose \(e>0\). Discard the at most \(\binom e2\) further branches in which two exceptions cover the same leaf. If \(a=1\), its own ordinary point in each remaining branch must meet an exception at its leaf: with ordinary entries only, the sole possibility is a fourfold cover (effective \(2-3=-1\)), which leaves at most one surplus. No remaining exceptional point could then be accommodated: it cannot be a singleton and, with no own points or paired exceptions left, it cannot be in a double (an ordinary value \(-1\) plus any nonzero exception cannot sum to \(-1\)). Thus each such branch has an own point adjacent to an exception. There are at most \(e(k-1)\) of these branches. For \(r\ge3\), \(k\le9\), and \(57-k-e-\binom e2\ge38>32\ge e(k-1)\); for \(r\le2\), the same strict inequality follows from \(k\le12,\ e\le2\) (at least 42 versus at most 22). Therefore \(a=0\) whenever \(e>0\).

In these branches all doubles are forbidden: two ordinary values sum to \(-2\), one ordinary forces the other coefficient to be zero, and two exceptional points at a leaf were discarded. The only partitions of positive surplus \(r\le4\) into covering defects are consequently one bucket of size \(r+1\ge3\), or two triples at \(r=4\). Every such bucket contains an exception: an all-ordinary sum with three through five terms is not \(-1\). Every exception is in one of these buckets, at most one in each. A single bucket forces \(e=1\), and uses \(r\ge2\) ordinary partners per branch of the same exceptional point. With \(e=1\) there are at least \(57-k-1\ge44\) branches left; each ordinary partner can be used at most once by the unique-common-neighbor property. This exceeds \(|T|-1\). The sole remaining case with any exceptions is therefore \(r=4,\ e=2\), with two triples. Each exception has coefficient \(1\) by its triple equation.

If \(e=0\), a nonsingleton bucket of size at most five made entirely of ordinary points is valid only when it is a fourfold bucket containing its own point. There is at most one own point per branch by the constant-count argument. Thus \(r=0\) or \(r=3\).

## Final check

For \(W=67\), only \(r=0,3\) remain, both with no exceptions. These have \(k=11,8\), respectively. For \(W=68\), the no-exception cases are \(k=12,9\), and the two-exception case has \(k=8\). If the center is outside, \(k\equiv1\pmod5\) permits only \(W=67,k=11\); all values would be \(-1\), contradicting zero sum. If the center is inside, the zero sum requires the total increment relative to the all-\((-1)\) word on its support to be \(W\bmod5\). For \(W=67\), the increments at \(k=11,8\) are respectively \(4,3\), neither equal to 2. For \(W=68\), the increments at \(k=12,9,8\) are respectively \(1,0,3+2+2\equiv2\), none equal to 3. This rules out both weights.

The next surplus threshold is \(r=5\), where an ordinary-only bucket of six genuinely becomes available. The present argument does not dispose of that threshold.
