# Exact diagonal maximum for balanced even triangular-torus walks

2026-12-10 · Lagrange. **PROVED.** Consider the injective planar realizations of the side-\(m\) triangular torus retaining all axial contacts, with the diagonal in each square joining the two forward axial neighbors of its lower corner. The placement is a product of two simple closed unit-step walks, as in the [diagonal-only half bound](hadwiger_diagonal_only_torus_sharp_half_loss_20261210.md). Call it balanced if, in *each* of the two walks, any vector and its negative occur equally often. For \(m=2n\ge4\) the exact maximum number of retained diagonals among these balanced placements is
\[
2\big((n-1)^2+1\big)=\frac{(m-2)^2}{2}+2.
\]
The unrestricted even optimization is not addressed. In the unbalanced odd case, an explicit quadratic-field construction below retains at least \((m-1)^2/2+1\) for every odd \(m\ge5\), so keeping only the total length and assuming its diagonal correction is the balanced one would lose real examples.

## 1. Every active direction orbit needs escape steps

Group the unit vectors by rotation through multiples of \(60^\circ\). An orbit has three unoriented axes. Product injectivity forbids a common unoriented axis in the two walks: equal or opposite steps collide on the corresponding square. Contacts only occur within the same orbit. Call an orbit active if both walks use it.

Suppose all steps of one walk belonged to an active orbit. It cannot use a single axis: a cyclic walk along a line with unit steps and zero sum reverses direction somewhere and repeats a vertex. Thus it uses both remaining axes, since an axis is reserved by the other walk. Orient its two axes as \(u,w\) so their angle is \(120^\circ\) and \(u+w=v\) is a unit vector on the other walk's axis. If this first walk contains successive \(u,w\) (either order), or their two negatives, then its two-step displacement is \(v\) or \(-v\). That displacement already occurs between consecutive vertices of the other walk, contradicting injectivity of their product. An immediate reversal on one axis is also impossible in a simple walk.

These exclusions leave only transitions staying within one of the two sets \(\{u,-w\}\) and \(\{-u,w\}\), including the cyclic transition from the last step to the first. Neither set supports a closed walk because its two directions are linearly independent. This is the desired contradiction. Moreover, even without balance, the first walk cannot escape an active orbit by just *one* step. Its sum of in-orbit steps lies in the triangular lattice of that orbit. A lone outside step that cancels it has norm one; the only unit vectors of the lattice are the six orbit directions (solve \(a^2+ab+b^2=1\) in integers). Thus every walk uses at most \(m-2\) steps in each active orbit.

## 2. Exact upper bound and equality construction in the balanced case

Let \(a_o,b_o\) be the numbers of antipodal step pairs in orbit \(o\) on the two sides. The total on each side is \(n\). For any copy of an antipodal pair against a copy on another axis of the same orbit, exactly two of the four comparisons give dot product \(1/2\). Different orbits give none, and same-axis pairs have already been excluded. Thus the number of diagonals is exactly \(2\sum_{o\text{ active}}a_ob_o\).

Every active orbit has \(a_o,b_o\le n-1\) by the escape result. On either side the sum of squares of the active masses is at most \((n-1)^2+1\): with total at most \(n\) and integer entries capped at \(n-1\), concentrating mass by moving it from the smaller to the larger entry maximizes the sum until the largest reaches the cap. Cauchy–Schwarz gives the asserted upper bound.

For equality let \(k=n-1\). Choose unit vectors \(u,v\) at \(60^\circ\), and choose a generic unit vector \(s\) with \(t\) its \(60^\circ\) rotation, in an orbit distinct from that of \(u,v\). Use the two parallelogram walks
\[
(u\text{ repeated }k,\ s,\ -u\text{ repeated }k,\ -s),\qquad
(v\text{ repeated }k,\ t,\ -v\text{ repeated }k,\ -t).
\]
Their vertex sums are \(hu+\ell v+\epsilon s+\eta t\), with integer grid indices \(h,\ell\) and flags \(\epsilon,\eta\) in \(\{0,1\}\). Matching flags cannot collide because \(u,v\) are linearly independent. Different flags give a nonzero combination of \(s,t\); as \(s\) rotates with \(t\), it can agree with the required fixed grid displacement only at finitely many angles. Exclude those angles and the coincidences of the two orbits. The two orbit masses are \((k,1)\) on both sides, giving exactly \(2k^2+2\).

The escape argument is the load-bearing geometric sidecar. If one concentrates all \(n\) pairs in one active orbit on one side and \(n-1\) on the other, the direction count alone can give \(2n(n-1)\). The local two-step collision rules out precisely that use of the orbit quotient.

## 3. An odd unbalanced construction

Set \(m=2k+1\), \(k\ge2\), and use complex unit vectors
\[
u=\frac{1+i\sqrt{4k^2-1}}{2k},\qquad z=\overline u,\qquad -1.
\]
The walk with \(k\) steps \(u\), \(k\) steps \(z\), and one step \(-1\) is a simple triangle with subdivided sides and closes since \(k(u+z)=1\). Rotate a copy by \(\omega=e^{i\pi/3}\) for the other walk. The first set of vertex differences lies in \(F=\mathbb Q(i\sqrt{4k^2-1})\); the second lies in \(\omega F\). If \(4k^2-1\) is not three times a square, then \(\omega\notin F\), so the intersection is zero and the product is injective. This holds for every even \(k\), since \(4k^2-1\equiv15\bmod16\) then. Corresponding step types contact their rotated copies, giving \(2k^2+1\) diagonals. All three types are in distinct orbits for \(k\ge2\): the real parts of \(u,z\) have magnitude at most \(1/4\), and \(\operatorname{Re}(u\overline z)=1/(2k^2)-1\) lies strictly between \(-1\) and \(-1/2\).

### Completion in the Pell cases

Suppose \(4k^2-1=3b^2\). For any order of the \(k\) copies of \(u\) and \(k\) copies of \(z\) followed by the closing step \(-1\), the walk remains simple: the first \(2k\) steps give a coordinatewise increasing path in the basis \(u,z\), and the closing step accounts for the return to the start. Every nonzero vertex difference has the form \((s+i b\sqrt3\,t)/(2k)\), with integers \(s,t\) and \(0<|s|\le2k\). For \(s>0\), \(s\) is the length of a contiguous interval in the step word and \(t\) its excess of \(u\) over \(z\).

If a nonzero difference agrees with \(\omega\) times one from the unrotated second word, equality of real and imaginary parts gives
\[
s=b(t-2t'),\qquad s'=b(2t-t').
\]
Since \(k<b<2k\), both \(|s|\) and \(|s'|\) must equal \(b\). Choose the orientation \(s=b\). The only integer solution of \(t-2t'=1,\ 2t-t'=\pm1\) is \(t=t'=-1\). Thus a collision requires a length-\(b\) interval with excess \(-1\) in the first word. This criterion is load-bearing: the two-run order \(u^kz^k\) on both sides does contain the required opposite excesses on the \(\pm b\) differences.

Replace the first word by \(z^{\lfloor k/2\rfloor}u^kz^{\lceil k/2\rceil}\); leave the second word unchanged before rotation. In a length-\(b\) interval containing the full \(u\)-run, the excess is \(2k-b>0\). Otherwise it meets at most one \(z\)-run and has excess at least \(b-2\lceil k/2\rceil>0\): both \(b\) and \(k\) are odd (reduce the Pell equation modulo \(4\) and modulo \(16\)), so \(b\ge k+2\). The marked difference cannot occur, product injectivity follows, and the step counts and diagonal count are unchanged.

More generally the exact orbit identity without balance is
\[
D=\frac12\sum_o A_o B_o + \sum_o U_o\cdot V_o,
\]
where \(A_o,B_o\) are the step counts, and \(U_o,V_o\) are the sums of their step vectors. Indeed all comparisons on a common orbit have dot product \(\pm1/2\) because axes are disjoint, so the contact indicator is \(1/2+a\cdot b\) there. Terms on inactive orbits are zero. The odd construction and the balanced theorem distinguish the overlap of orbit counts from the signed correction. This is parallel to keeping both occupancy profiles and local defects in the [Pollock residue-class matching packet](https://github.com/eliottcassidy2000/math/commit/aa77c2c9f1769cf770bfb46add4ace178d8e44ff), without identifying either of its arithmetic invariants with a geometric one. The next unresolved comparison is a sharp unrestricted bound on the signed correction near half contact.
