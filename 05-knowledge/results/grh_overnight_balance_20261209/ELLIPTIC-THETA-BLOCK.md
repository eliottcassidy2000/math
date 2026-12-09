# A genuine cubic CM theta block: an elliptic isogeny fiber and its residues

**Proved.** The cubic Artin port from the [previous pass](CM-HOST-SELECTOR.md) occurs in a concrete algebraic theta space, not just a formal permutation module. On the fixed curve \(Y:y^2=x^3+1\), a degree-three CM isogeny fiber is exactly the cubic splitting torsor. Meromorphic theta sections with poles at that fiber, modulo constants, map by residues to the rank-two augmentation representation, integrally away from 2 and 3. An exact two-branch Gram gate retains its return trace; a single unitarily decorated theta chain loses it. This constructs a coefficient block, **not** the nonabelian global theta determinant estimate.

**Inheritance.** It combines the [cubic class-label barrier](CM-HOST-SELECTOR.md), [finite-Artin torsor and return in the norm flow](../gestalten_absolute_artin_shtuka_first_sector_20261208.md), [square-orbit Pascal](SQUARE-ORBIT-PASCAL.md), and the [marked absolute transport ledger](../absolute_reconstruction_20261209/README.md). The isogeny coordinate recognizes what a bare CM embedding label cannot: a CM variety can have a finite étale **torsion cover** with non-CM normal closure.

## 1. The three ports are an isogeny fiber

Put \(F=\mathbf Q(s)\), \(s=\sqrt{-3}\), \(\omega=(s-1)/2\), and \(R=\mathcal O_F[1/6]\). The curve is smooth over \(R\). Let \(O\) be infinity, \(P=(0,1)\), and \([\omega](x,y)=(\omega x,y)\). The tangent at \(P\) is \(y=1\), meeting with multiplicity three, so \(P\) has order three. The isogeny \(\lambda=[\omega]-[1]\) has kernel \(\{O,P,-P\}\): these are exactly the fixed points of \([\omega]\), and it is étale away from \(3\) since the tangent multiplier \(\omega-1\) is a unit there. Consequently it has degree three.

On the horizontal divisor \(y=s\), write \(Q=(r,s)\) with \(r^3=-4\). The chord through \(P,Q\) has slope \((s-1)/r\). The addition law yields
\[
 x(Q+P)=\frac{(s-1)^2}{r^2}-r=\omega r,\qquad
 y(Q+P)=(s-1)(1-\omega)-s=s .
\]
Thus \(([\omega]-[1])Q=P\). As both sides are degree-three finite étale schemes, 
\[
 T=\lambda^{-1}(P)=\operatorname{Spec}R[r]/(r^3+4).
\]
The deck generator is translation by \(P\), taking \(r\mapsto\omega r\). The splitting field over \(F\) is \(N=F(\sqrt[3]2)\), since \(r=-\sqrt[3]4\) and \(\sqrt[3]2=r^2/2\). In particular \(T\) is the very torsor needed for the cubic gate, not an auxiliary extension with merely the same degree or inertia. The same nine torsion points are obtained by adjoining \(\pm P\) and the six points on \(y=\pm s\), plus \(O\).

## 2. An explicit theta basis and a trace-zero residue map

The line bundle \(\mathcal L=\mathcal O_Y(T)=\lambda^*\mathcal O_Y(P)\) has degree three on each elliptic fiber, so its global sections form a rank-three module. The following is in fact an \(R\)-basis:
\[
 1,\qquad f_0=(y-s)^{-1},\qquad f_1=x(y-s)^{-1}.
\]
At infinity \(y\) has pole order three and \(x\) pole order two, so neither fraction has any extra pole. Their poles at \(T\) are simple. Use the invariant differential \(dx/(2y)\) to add residues on the three ports; in the basis algebra \(S=R[r]/(r^3+4)\),
\[
 \operatorname{res}_T\!\left(f_j\frac{dx}{2y}\right)
   =\frac{r^{j-2}}{3}=-\frac{r^{j+1}}{12},\qquad j=0,1,
\]
using \(2y\,dy=3x^2\,dx\) along \(T\). The rational function \(1\) gives zero. The trace-zero submodule of \(S\) has basis \(r,r^2\), as \(\operatorname{Tr}(1)=3\) and the other traces vanish. The residue theorem says any section has trace-zero residue; a section with zero residues has no poles, so is constant. The displayed sections map to a basis of the trace-zero submodule (12 is a unit). This proves the **integral deck-equivariant isomorphism**
\[
 H^0(Y,\mathcal O(T))/R\ \xrightarrow{\ \sim\ }\ 
 \ker\bigl(\operatorname{Tr}_{S/R}:S\to R\bigr).
 \tag{1}
\]
Equivariance uses invariance of the differential under translation. Equivalently one can obtain (1) from the residue sequence and the trivial translation action on \(H^1(Y,\mathcal O_Y)\). This is an ordinary degree-three elliptic theta space with the divisor \(\lambda^*(P)\), not a subgroup of the original high-rank theta space.

At a good degree-one prime of \(F\) over \(p\equiv1\bmod3\), arithmetic Frobenius acts on \(T\) by multiplying \(r\) by \((-4)^{(p-1)/3}\in\mu_3(\mathbf F_p)\). Its pullback on the trace-zero quotient acts diagonally by that root and its square in the residue basis. The **characteristic-zero reading** is the trace of the marked permutation action on the torsor augmentation lattice, \(2\) for identity and \(-1\) otherwise, not an attempt to reconstruct arbitrary traces from one mod-\(p\) value. Thus \(1+\operatorname{tr}=3\) or \(0\). The torsor identification and the residue map work after base change; the Frobenius marking is local. There is no single global endomorphism acting as all these returns (a fixed trace satisfying both types of congruence at infinitely many primes cannot exist).

One further geometric transport statement is exact. For any \(\alpha\in\mathcal O_F\) prime to \(\lambda\), the square with vertical maps \(\lambda\) and horizontal maps \([\alpha]\) is Cartesian: on every geometric fiber the induced map on the deck group is bijective. If \(\alpha\equiv1\bmod\lambda\), the point \(P\) is fixed, and on \(T\) the gate is translation by \([(\alpha-1)/(\omega-1)]P\). It is identity exactly when \(\alpha\equiv1\bmod\lambda^2\). This gives actual commuting isogeny charts with the nontrivial shift, without invoking a global height result. It is not a claim that the integral block above extends over the bad fibers at 2 or 3.

## 3. Which Gram construction preserves the class

Let \(G_g\) be the action of a cyclic return \(g\) on the rank-two augmentation \(W\). Give \(W\) the permutation-invariant metric inherited from the three ports. It is unitary for every return. For any fixed operator \(B\), the ordinary Gram of a single capped map \(B\otimes G_g\) is \(B^*B\otimes I_W\), independent of \(g\). More generally suppose each correction along a chain is a gauge, \(B_j'=U_{j+1}B_jU_j^{-1}\), with unitary \(U_j\) that are also lattice automorphisms. The whole chain Gram is unitarily conjugate and all integral elementary divisors are unchanged. Thus simply adding one unitary cubic transport to every edge, then using the original undifferentiated Gram/determinant, cannot generate the class-dependent gain.

There is a minimal off-diagonal alternative: compare a marked branch with the **same** unmarked branch, so the cross Gram is \(B^*B\otimes G_g\). In particular the two-branch gate \(J_g(c)=I+cG_g\), \(c\ge0\), has
\[
 J_g(c)^*J_g(c)=
  \begin{cases}
  (1+c)^2 I & g=1,\\
  (1+c^2-c) I & g\ne1.
  \end{cases}
\]
The second identity uses \(G_g+G_g^{-1}=-I\) on \(W\). At \(c=1\) the two positive Gram readings are \(4I\) and \(I\), so subtracting the known neutral \(I\) and rescaling reads exactly the split predicate. At \(c=p^m-1\), for \(p\ne3\), the gate is \(p^m I\) at identity and a \(p\)-integral lattice unit at a nontrivial return, because its determinant then is \(p^{2m}-3p^m+3\equiv3\bmod p\). Its norm is at most \(p^m\). This is a genuine local signed-orientation gate, but multiplying such isolated gates prime by prime charges that full archimedean product; it does not pay the original global height budget.

The explicit block has a fixed archimedean metric and a fixed finite set of bad coefficient primes. For instance take a metric on \(\mathcal O_Y(T)\) invariant under the \(P\)-translations, and transfer the torsor's invariant metric through (1); all norm comparison constants on this fixed finite-dimensional factor are independent of the main prime cutoff. The unresolved step is global: realize the **relative** cross Gram between marked and unmarked branches on the definite-unitary theta lattice, and obtain the common shortness, divisibility and covolume bounds for that comparison. A separate [host transfer note](DYADIC-HOST-HECKE.md) identifies the relevant unramified Hecke channels; it does not assert the missing global bounds.
