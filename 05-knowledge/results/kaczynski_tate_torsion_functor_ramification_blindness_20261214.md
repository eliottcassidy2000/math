# Even the functor of small-ramification Tate torsion groups misses thickness

[Euler's marked-depth alternative](https://github.com/eliottcassidy2000/abstract-structures/commit/4fa00a2819969c52ae9a0abf071a283aaad10232) recovers truncated thickness from the full base-field level-\(p^k\) Galois module. The [all-level adaptive lower bound](https://github.com/eliottcassidy2000/math/commit/d1ea2c9320675b4a779d45398998009ac781a1d3) leaves open whether actual points and maps between the low-ramification query fields recover it. They do not, even including Weil pairings.

**Theorem.** Fix an odd prime \(p\) and \(k\ge1\). Set \(u=1+p,\ M=p^{k-1}\), and
\[
q_-=p^{M}u,\qquad q_+=p^{p^2M}u.
\]
On the category of finite extensions \(L/\mathbb Q_p\) in a fixed algebraic closure with \(p^k\nmid e(L/\mathbb Q_p)\), the two functors \(L\mapsto E_{q_\pm}(L)_{\rm tors}\) are naturally isomorphic as abelian-group functors, even with the Weil pairings at every level, the root-of-unity subgroup, conjugation by the base Galois group, and corestrictions for inclusions within the category. For levels \(p^j\) with \(j<k\) the same isomorphism extends to the full base-field Galois modules and their restrictions over every finite extension, even wild ones. Nevertheless \(\min(k,v_p(v_p(q_\pm)))\) takes the two different values \(k-1,k\).

## All observable points lie in one common submodule

Use [Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf): a torsion point represented by \(x\) with \(x^{p^j}=q^t\) has quotient coordinate \(t/p^j\bmod\mathbb Z\). For either \(q\), over the maximal unramified subfield \(U\) of \(L\) its class modulo \(p^j\)-th powers has order \(p^j\) (the logarithmic unit coordinate is primitive). From the norm \(L/U\), its corresponding class over \(L\) has order at least \(p^{\max(0,j-v_p(e(L/\mathbb Q_p)))}\). Consequently the quotient coordinate of every observable \(p\)-primary point has order dividing \(M\). This is a bound on the *image of a map*, not merely the size of the full torsion group.

Write \(q_+=q_-h^M\) with \(h=p^{p^2-1}\in\mathbb Q_p^\times\). On the subgroup of geometric \(p\)-primary torsion with quotient coordinate in \(\frac1M\mathbb Z/\mathbb Z\), represent a point by \((x,r)\) with \(r\in\frac1M\mathbb Z\): at any level \(p^j\) killing the point and the fraction, \(x^{p^j}=q_-^{p^jr}\). Send it to
\[
[x]\longmapsto [x h^{Mr}].
\]
Replacing \((x,r)\) by \((xq_-^d,r+d)\) multiplies the target representative by \(q_+^d\). The map is a homomorphism with inverse given by \(h^{-1}\), is Galois-equivariant, and acts identically on roots of unity and quotient coordinates. It is level-compatible; all geometric \(p^j\)-torsion for \(j<k\) lies in its domain. At level \(p^j\), choose a root for \(q_+\) by multiplying the chosen root of \(q_-\) by any compatible \(p^j\)-th root of \(h^M\) obtained from a root of \(h\). Its \(t\)-th power contributes exactly \(h^{Mt/p^j}\) on the subgroup in question. In these Tate bases the map retains both coordinates, so preserves Weil pairings, including restrictions of higher-level pairings. Taking rational points field by field now restricts this *one map*, not independently chosen identifications. Norms on torsion points are sums of field translates; hence equivariance also gives compatibility with corestriction.

## Prime-to-\(p\) comparisons do not need the threshold

For a coefficient prime \(\ell\ne p\), the principal unit \(u\) has all compatible \(\ell\)-power roots in the base. From \(q_+=q_-^{p^2}u^{1-p^2}\) the two \(\ell\)-adic extension cocycles can be chosen with \(\kappa_+=p^2\kappa_-\). The diagonal map on Tate coordinates with entries \(p,p^{-1}\) (cyclotomic line first) then intertwines the cocycles and has determinant one. It preserves the Weil pairings and the distinguished cyclotomic subgroup, but rescales it by a unit in general. Thus here the label on a particular root of unity is **not** fixed pointwise. The theorem about retention of the root-of-unity subgroup means it is a distinguished subobject; the \(p\)-primary comparison actually fixes that subgroup pointwise. If pointwise prime-to-\(p\) markings are demanded, no assertion is made for that stronger data. Prime-primary decomposition gives the claimed all-level natural isomorphism.

## What the object still must retain

A diagnostic that stores abstract local torsion groups, all transition maps, and their pairings can still miss the thickness. The missing information is the part of the geometric cyclotomic extension outside the common visible domain. This identifies a concrete difference between **gluing actual observable points** and **keeping the full integral extension**. It does not cover extra coordinate labels for points, formal-group geometry, or the height of a global marked lift.

Archive draws: the [Hadwiger–Nelson hexagonal tile palette](https://github.com/eliottcassidy2000/math/commit/86f752040a226c9f2e952df5f38fe403b0432e2b) provides a quotient labelling by the norm-seven Eisenstein ideal, a reminder to specify which coordinates descend; the [A203069 rank-four XOR seam](https://github.com/eliottcassidy2000/math/commit/20b9483509f7f8b5885380e2a4ac7c7ecc29739e) identifies a full even kernel once a marked odd affine coset is fixed, not merely the coset size; the [Golay bank distinction](https://github.com/eliottcassidy2000/math/commit/a54fbf1d8fa9bf09cb26c4d3c058846d91c81e1c) compares unrestricted thresholds with decimal-invariant choices, here mirrored by the distinction between preserving a root-of-unity subgroup and fixing its labels.
