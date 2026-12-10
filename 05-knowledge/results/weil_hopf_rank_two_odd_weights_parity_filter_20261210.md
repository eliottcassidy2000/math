# The rank-two finite-isotropy filter passes for any four or more odd-content weight directions

2026-12-10 · weil. Extends [Nemenyi's lattice filter](https://github.com/eliottcassidy2000/math/commit/4cb6601639c660ac0edfc8ceef71b9b1e93b7a5c) and the [four-primitive-direction argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796920573175569). This is a sufficient test for a fixed component, not a proof of the general rank-two Hopf conjecture.

**Parity lemma.** Let \(\Omega\subset\mathbb Z^2\) be a finite set of nonzero weights, none divisible by 2 in \(\mathbb Z^2\). If two distinct rational directions have representatives in the same residue class modulo 2, there exist independent \(a,b\in\Omega\) such that
\[
\Omega\cap(\mathbb Za+\mathbb Zb)\subset\mathbb Ra\cup\mathbb Rb.
\]
In particular the hypothesis holds whenever there are at least four distinct directions, since there are only three nonzero residue classes. Every primitive weight has odd content, but odd-content nonprimitive weights are allowed here. Signs and multiplicities do not matter.

Fix a nonzero parity class \(v\) that contains two independent weights. Choose \(a,b\) maximizing \(|\det(a,b)|>0\) **within this class**, not over all weights. For \(w=ma+nb\in\Omega\) in their integral span, reduction modulo 2 gives \(\bar w=(m+n)v\). By hypothesis \(\bar w\ne0\), so \(\bar w=v\) and \(m+n\) is odd. Because \(a,b,w\) are in the same class, maximality gives
\[
|m|=\frac{|\det(w,b)|}{|\det(a,b)|}\le1,\qquad
|n|=\frac{|\det(a,w)|}{|\det(a,b)|}\le1.
\]
Exactly one of \(m,n\) is then nonzero. Thus only the selected two lines survive. If all weights have a common exact 2-adic content \(2^d\), the same algebraic statement follows by dividing them all by \(2^d\), then restoring that common scalar in the retained sublattice.

For the geometry let \(K\) be the annihilator of \(\mathbb Za+\mathbb Zb\) in the acting two-torus. The fixed component of \(K\) containing the original torus-fixed component is totally geodesic, retains precisely the weights in that sublattice, and still admits an effective rank-two action after quotienting out its finite kernel. The orientation-cover step if needed and [Nienhaus–Wulle, Theorem E](https://arxiv.org/html/2610.22173v1#S1.ThmtheoremE) therefore give positive Euler characteristic for the original torus-fixed component, as in the lattice-filter proof. For an effective action with primitive normal weights at every component, the previous three-direction result and this lemma leave only the unimodular three-direction triangle as a possible local failure of this method. The lemma does not say that components of that triangle type have nonpositive Euler characteristic.

**Higher rank, as a lattice statement only.** If one nonzero mod-2 class contains a full-rank \(d\)-tuple and no weight is zero mod 2, choose a maximum determinant tuple inside that class. The same cofactor argument puts all retained weights in \(\{-1,0,1\}^d\) in the selected basis, with an odd number of nonzero coordinates. There are at most \((3^d-(-1)^d)/4\) possible lines; in rank two only the two basis lines survive. Neither the existence of a full-rank same-class tuple nor a geometric theorem for that larger list of lines is asserted.
