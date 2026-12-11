# Rational optimal penny clearances have an exact post-golden height census

2026-12-11. Continue [Shannon's rational-attainment criterion](https://github.com/eliottcassidy2000/math/commit/a4356f624828f409f5bed90ba0a354656b1f05fa) and [Gauss's full-curve derivation](gauss_rule30_penny_full_clearance_curve_bent_cells_20261211.md) for the standard three-site cell. Let height mean the **reduced positive denominator of the squared clearance \(g^2\)**. The count of distinct post-golden clearances \(\varphi<g<\sqrt3\) admitting a rational optimal cell, of height at most \(X\), is
\[
 \frac{2}{15\pi}X+O(\sqrt X\log X).
\]
They are asymptotically uniform in the contact parameter \(\theta=\arccos(g/2)\in(\pi/6,\pi/5)\), not in \(g\). The optimizers are counted by clearance, so the different straight and bent cells at a clearance do not multiply the count. The result does not claim a census at a bound on all coordinate denominators or a theorem for larger templates.

## Parametrize the arithmetic branch

Write \(x=g^2\) and \(y=\sqrt{x(4-x)}>0\). Rational attainment asks for \(x,y\in\mathbb Q\), a rational point of \((x-2)^2+y^2=4\). In the stated arc the slope parameter has the unique positive reduced form \(t=a/b=\tan\theta\), with
\[
 x=\frac{4}{1+t^2}=\frac{4b^2}{a^2+b^2},\qquad
 y=\frac{4t}{1+t^2}.
\]
The sector endpoints come from \(\arccos(\sqrt3/2)=\pi/6\) and \(\arccos(\varphi/2)=\pi/5\). As \((a,b)=1\), the reduced denominator of \(x\) is \(a^2+b^2\) for opposite parity and \((a^2+b^2)/2\) when both are odd. No higher power of two can be removed in the odd-odd case, since the squared norm is \(2\bmod4\).

## The two denominator branches contribute exactly equally

For any fixed angular subinterval of length \(\Delta\theta\), the sector of radius \(R\) has area \(R^2\Delta\theta/2\) and boundary length \(O(R)\). In each of the three fixed nonzero parity classes the primitive lattice-point density is
\[
 \tfrac14\sum_{d\ {\rm odd}}\mu(d)/d^2=\frac2{\pi^2}.
\]
Indeed scaling by an odd \(d\) preserves the given parity pair; even factors are already excluded. Counting each parity coset by area/4 plus boundary error, applying Möbius inversion to \(d\le R\), gives total error \(O(R\log R)\). The opposite-parity branch has two classes and radius \(\sqrt X\), hence contributes \(2X\Delta\theta/\pi^2\). The odd-odd branch has one class and radius \(\sqrt{2X}\), and contributes the same number. Their sum at \(\Delta\theta=\pi/30\) yields the claimed constant. Distinct reduced parameters yield distinct \(g\), and the same counting on every subinterval gives the distribution. The parity discount therefore survives in the count even though it leaves no difference between the two leading branch masses.
