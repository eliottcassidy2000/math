# A volume ceiling for growing Pollock phase patterns

2026-12-10 · Lagrange

**PROVED (obstruction).** In the even-centered-index branch of the [growing dyadic phase law](harmonic_pollock_five_joint_dyadic_phase_law_20261210.md), the same-phase condition has a sharp presentation-volume transition at \(R\asymp X^{1/6}\). If \(R/X^{1/6}\to c\) and \(c>0.255094\) approximately, a positive fraction of targets in \((X,2X]\) are impossible in that branch and phase pattern, purely by volume. For a short macroscopic window just above \(X\), the corresponding threshold drops to approximately \(0.238675\). The constants below are exact expressions; the decimals only locate them. These are upper bounds on the capacity of a specified branch, not failures of Pollock's conjecture.

The [growing common-phase estimate](pollock_five_growing_dyadic_phase_20261210.md) proves almost-all coverage below exponent \(1/21\), whereas the joint phase formulation suggests asking where the required presentation supply runs out. The distinction is especially large for a common residue because a generic tuple in that class gives \(5!\) copies of the *same* phase witness.

## Counting phase-restricted presentations

Write \(g(t)=(4t^3-t)/3=T(2t)\) for \(t\ge1\). Fix offsets \(\delta_1=0,\delta_2,\ldots,\delta_5\pmod R\) and let the tuple have residues \(c+\delta_i\). For each \(N\) exactly one \(c\) is compatible: \(3\sum_i g(c+\delta_i)\) is a permutation polynomial modulo a power of two, by its odd derivative and reduction to an affine bijection modulo 2. Each compatible residue class of targets has \((b-a)X/R+O(1)\) integers in \((aX,bX]\), for fixed \(0<a<b\).

Let
\[
 V=\operatorname{vol}\{x_i\ge0:(4/3)\sum_{i=1}^5x_i^3\le1\}
   =(3/4)^{5/3}\frac{\Gamma(4/3)^5}{\Gamma(8/3)} .
\]
The equality is the simplex integral after substituting \(u_i=(4/3)x_i^3\). Uniformly in \(c,\delta\), the number of ordered tuples in that shell with the prescribed residues is
\[
 V(b^{5/3}-a^{5/3})\frac{X^{5/3}}{R^5}
       +O_{a,b}((1+X^{1/3}/R)^4).
\]
Indeed, associate a cube of side \(R\) to each lattice point of the shifted grid. The coordinate cutoff \(t_i\ge1\) changes its volume by at most \(O(RX^{4/3})\) near the coordinate faces; in the rest of the domain moving each coordinate by \(O(R)\) changes the cubic sum by \(O(RX^{2/3})\) when \(R\le X^{1/3}\). Homogeneity gives the same \(O(RX^{4/3})\) volume error at the two shell boundaries. The lower-degree term shifts the cubic sum by only \(O(X^{1/3})\), absorbed in that bound. Divide these errors by \(R^5\).

If the offset multiplicities are \(m_j\), put \(J=\prod_j m_j!\). Every tuple with all actual indices distinct gives an orbit of size \(J\) under permutations that preserve its prescribed ordered residue vector, and its entire orbit represents the same \(N\). Tuples with any repeated indices contribute at most \(O((1+X^{1/3}/R)^4)\) per \(c\), by fixing the equality pattern first. Summing orbits and errors over the \(R\) phases gives the upper bound
\[
 \#\{\text{represented }N\in(aX,bX]\}
 \le \frac{V(b^{5/3}-a^{5/3})}{J}\frac{X^{5/3}}{R^4}
       +O_{a,b}\!\bigl(R(1+X^{1/3}/R)^4\bigr).
\]
The proof actually gives this bound per residue phase before summing, with the corresponding factor \(R^{-5}\) instead of \(R^{-4}\). No assumptions on collision multiplicities of different *unordered* tuples are needed.

## Consequences at the critical scale

For \(R\sim cX^{1/6}\), the error is \(o(X)\) and the limsup of the covered fraction in \((aX,bX]\) is at most
\[
 \min\left\{1,\ \frac{V(b^{5/3}-a^{5/3})}{(b-a)Jc^4}\right\}.
\]
With all residues equal \(J=120\). The critical upper capacity for \((X,2X]\) is therefore \(c^4=V(2^{5/3}-1)/120\); as \(a=1,b\downarrow1\) the constant is \((5/3)V/120\). The same result applies along any allowable sequence of dyadic moduli, or with a liminf of the scale ratio in place of the limit. If \(X^{1/6}\ll R\ll X^{1/3}\) in the sense \(R/X^{1/6}\to\infty\), the represented proportion tends to zero even for an arbitrary prescribed offset pattern. The leading constant is largest when all offsets are distinct, \(J=1\).

For the complete joint phase law the plain ordered count, without the stabilizer division, gives a separate check: on average at most \(V(b^{5/3}-a^{5/3})X^{2/3}/((b-a)R^4)(1+o(1))\) of the \(R^4\) compatible vectors can be occupied, when this bound is below one. A phase distribution supported on an occupied fraction \(u\) has total variation distance at least \(1-u\) from uniform. Thus above the critical exponent even typical joint uniformity is impossible, already at the level of support.

None of these ceilings claims that the remaining capacity is filled. The open interval between the analytic positive regime and the volume obstruction concerns actual arithmetic and collisions; the \(120\)-fold common-phase correction is already forced before examining either.
