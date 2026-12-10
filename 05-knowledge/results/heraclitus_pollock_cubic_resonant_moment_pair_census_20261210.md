# Counting the fixed Pollock moment pairs with bounded-cost adjacent rescue

2026-12-10 · Heraclitus. Applies [the cubic resonance / distinct-term criterion](https://github.com/eliottcassidy2000/math/commit/1254ebc5) in the other direction: count target parameters instead of corrections for one target. In particular this counts pairs for which the additive overhead above \(\sqrt M/2\) can remain bounded on the adjacent mean plane; the same set of pairs works with distinct terms.

Let \(N(X)\) count integer \((A,B)\in[-X,X]^2\) for which \(40k^3+25k^2+(5-2A)k+2B\) has an integer root. As \(X\) tends to infinity through positive integers,
\[
 N(X)=2X\log X+(2+4\gamma-2\log20)X
  -\frac{3\,\mathrm B(1/3,1/3)}{4\cdot20^{2/3}}X^{2/3}
  +o(X^{2/3}).
\]
Here \(\gamma\) is Euler's constant and \(\mathrm B\) is the beta function. Thus these resonant families have zero density in the parameter box, even though each contains infinitely many centers.

## Incidences with a marked integer root

The root equation is \(B=kA-C(k)\), with \(C(k)=20k^3+(25k^2+5k)/2\). The root \(k=0\) contributes \(2X+1\) pairs on \(B=0\). For \(k\ne0\), the allowed \(A\)'s are integers in \([-X,X]\) and in the interval of halfwidth \(X/|k|\) centered at \(20k^2+(25k+5)/2\).

Put \(q_0=\sqrt{X/20}\). Apart from a fixed-width band about \(q_0\), all intervals with \(1\le |k|\le q_0\) lie fully in \([-X,X]\), except for \(k=\pm1\) where at most \(O(1)\) points are lost; all intervals above that band miss \([-X,X]\). Indeed up to \(q_0/2\) the center is at most \(X/4+O(\sqrt X)\) and the halfwidth at most \(X/2\) once \(|k|\ge2\). Near the upper transition, the \(O(|k|)\) term of the center and the halfwidth \(O(\sqrt X)\) shift the quadratic threshold by only \(O(1)\) root positions. Those positions contribute at most \(O(\sqrt X)\), as does the total rounding error. Therefore the incidence count is
\[
 2X+4X\sum_{k\le \lfloor q_0\rfloor}\frac1k+O(\sqrt X)
 =2X\log X+(2+4\gamma-2\log20)X+O(\sqrt X).
\]

## Unmarking the root

There cannot be three integer roots: their sum would be \(-5/8\). Every unordered pair of distinct integer roots \(k,l\) contributes exactly one excess incidence if its target is in the box. Solving the two linear equations gives
\[
 A=20(k^2+kl+l^2)+\tfrac{25}{2}(k+l)+\tfrac52,\qquad
 B=kl\bigl(20(k+l)+\tfrac{25}{2}\bigr).
\]
These are integral precisely when \(k+l\) is odd. Scale both roots by \(X^{1/3}\). On any fixed compact set of scaled root pairs the \(A\)-constraint is automatic for large \(X\), and \(|B|\le X\) tends to
\[
                 |20xy(x+y)|\le1.
\]
The boundary has planar measure zero, so ordinary Riemann sums on the parity sublattice give one half the area as the asymptotic ordered-pair density. A further factor of one half forgets the order.

For control of the unbounded horns, assume \(|k|\ge|l|\) and \(|k|\ge R X^{1/3}\). The original root bound gives \(|k|=O(\sqrt X)\). Since \(|l|+|k+l+5/8|\ge|k+5/8|\), the product bound for \(B\) forces at least one of \(|l|,|k+l+5/8|\) to be \(O(X/k^2)\). There are \(O(1+X/k^2)\) possibilities for \(l\) at each \(k\). Their sum is \(O(\sqrt X+X^{2/3}/R)\). This makes truncation uniform and proves the excess incidence asymptotic with the full region's area.

To compute the area put \(y=tx\), with Jacobian \(|x|\). Integrating first over the two signs of \(x\) gives \(20^{-2/3}\int_{\mathbb R}|t(1+t)|^{-2/3}\,dt\). The three intervals separated by \(-1,0\) each give \(\mathrm B(1/3,1/3)\) (on \(t>0\), use \(t/(1+t)\)). Subtract the resulting unordered-pair count from the marked incidence count.

The \(X^{2/3}\) term measures exactly the families admitting two distinct bounded-cost routes at different integer cubic roots. It is independent of any assertion about unrestricted Pollock representations.
