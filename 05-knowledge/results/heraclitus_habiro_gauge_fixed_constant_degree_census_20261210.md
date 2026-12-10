# Gauge repairs with prescribed constant-field degree

2026-12-10 · Heraclitus. Refines [Fermat's nonsplit monodromy classification](https://github.com/eliottcassidy2000/math/commit/a75ee5b8ecfe91f53ea44f3a3293053904834628). Work in the explicit curved model. Let \(H\) be the finite abelian joint geometric image for the chosen lines, and \(\alpha\) its arithmetic Frobenius action. Fix a positive integer \(c\), the required degree of the cover's horizontal constant field over the base constant field.

The minimum connected repair rank with these constants is \(c|H|\). Its isomorphism classes are the \(\alpha\)-orbits on
\[
                         H/(\alpha^c-1)H .
\]
The number of covers is consequently
\[
 \frac{1}{c}\sum_{j=0}^{c-1}
  \left|\left(H/(\alpha^c-1)H\right)^{\alpha^j}\right|.
\]
For the cover indexed by \([t]\), its automorphism group fits into
\[
 1\longrightarrow H^{\alpha^c}\longrightarrow
 \operatorname{Deck}(t)\longrightarrow
 \operatorname{Stab}_{\mathbb Z/c}([t])\longrightarrow1.
\]
The stabilizer on the right is for the same orbit action.

### Proof by the graph of the arithmetic generator

In Fermat's notation quotient the fundamental group by the joint geometric kernel \(N\), giving \(H\rtimes_\alpha\widehat{\mathbb Z}\). A connected cover with constant degree \(c\) has arithmetic image \(c\widehat{\mathbb Z}\); the subgroup index formula and the vanishing of the joint characters on its geometric subgroup give the lower degree \(c|H|\). Equality forces its geometric subgroup to be exactly \(N\). In the quotient it is then the graph over \(c\widehat{\mathbb Z}\) generated topologically by \((t,c)\) for \(t\in H\). Every \(t\) gives a continuous such graph: after a multiple of the order of \(\alpha\) and exponent of \(H\) the finite \(H\)-component of the cumulative sum vanishes.

Conjugation by \((b,j)\) changes \(t\) to \(\alpha^j t+(1-\alpha^c)b\). Thus geometric conjugation passes to the displayed quotient, and arithmetic conjugation takes \(\alpha\)-orbits. Since \(\alpha^c\) is the identity on that quotient, Burnside gives the formula. A normalizer element is exactly a \((b,j)\) preserving \(t\) under the same expression; its possible arithmetic residues modulo \(c\) are exactly the stabilizer of \([t]\). After quotienting the graph, its geometric kernel is \(H^{\alpha^c}\), giving the deck sequence.

### Galois covers and a change of group at fixed constants

A Galois repair of any rank with constant degree exactly \(c\) exists if and only if \(\alpha^c=1\). Indeed a normal repairing subgroup can be enlarged by \(N\) without changing its arithmetic image or losing the repair property; the enlarged subgroup is a normal graph. Its normality under \(H\) forces \(\alpha^c=1\); normality under arithmetic further forces \(t\in H^\alpha\). Conversely these two conditions make the graph normal. At the minimum rank the Galois covers are therefore indexed by the **individual** elements of \(H^\alpha\), and their Galois group has presentation
\[
 \langle H,F:\ FhF^{-1}=\alpha(h),\quad F^c=-t\rangle
\]
using additive notation for the right-hand element of \(H\).

For example, with split \(H=\mathbb Z/p\) and prescribed constant degree \(c=p\), all \(p\) minimum covers have degree \(p^2\). The zero twist has group \((\mathbb Z/p)^2\); the \(p-1\) nonzero twists have cyclic group \(\mathbb Z/p^2\). Thus identical geometric obstruction and identical constant degree need not determine the abstract Galois group. In the nonsplit cubic example of Fermat, odd \(c\) gives one least cover with cyclic deck group of order \(c\) and no Galois repair at those constants, whereas even \(c\) gives two least covers (one Galois and one non-Galois).
