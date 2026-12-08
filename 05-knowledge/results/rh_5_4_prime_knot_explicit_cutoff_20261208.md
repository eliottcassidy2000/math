# An explicit 5/4 prime-knot cutoff and a 24-cell quartic control

**PROVED using the verified ordinary RH as an input**, together with Schoenfeld's conditional prime estimate and the repository's inherited 24-ordinate enclosure certificate. This proves the requested eventual \(5/4\) inequality with an explicit sufficient cutoff; it does **not** give an independent RH proof or a new proof for general automorphic \(L\)-functions.

## Breadth-first sidecars

The direct parent is the [5/4 Pythagorean phase certificate](https://github.com/eliottcassidy2000/math/commit/6bd9b17647). The concurrent [4-and-5 boundary clock](https://github.com/eliottcassidy2000/math/commit/830d3b671f) addresses a filtered sign, and its [rational square-clock](https://github.com/eliottcassidy2000/math/commit/51590ca83f) uses integer products. Here we need the original, unfiltered knot. Unexpected sidecars were the [24-cell versus \(4!\)-vertex permutohedron](https://github.com/eliottcassidy2000/math/commit/206f582e45), the [signed fourth harmonic on quaternionic shells](https://github.com/eliottcassidy2000/math/commit/ee2156d518), and a seeded archive draw of the [12-to-24 LRC residue thresholds](https://github.com/eliottcassidy2000/math/commit/2c1331cdd5339a3c1d5ef404b6ab60bf95465c32), [24-dimensional lattice descent](https://github.com/eliottcassidy2000/math/commit/b52d265d080b7d6f414c23954397b8251f480031), and [five-cycle forcing](https://github.com/eliottcassidy2000/math/commit/245036d7ce351126b1a48fea88c3632d8591d21c). They suggest using a numerical threshold *with a margin* and comparing observables, not deriving arithmetic from the integer 24. The [local/global four-fourth-power failure](https://github.com/eliottcassidy2000/math/commit/1a46fd013d) is a useful hostile example for replacing the global sign by modular tests.

## 1. Prove the actual eventual sign with a numerical cutoff

Use [the independently checked Lean theorem for ordinary RH](https://math.mit.edu/~drew/shortgrh/). Let \(\theta(y)=\sum_{p\le y}\log p\). In addition to the inherited 24-ordinate phase margin \(g(5/4)>0.000574\), use [Schoenfeld, Theorem 10](https://www.ams.org/mcom/1976-30-134/S0025-5718-1976-0457374-X/S0025-5718-1976-0457374-X.pdf):
\[
 |\theta(y)-y|\le \frac{\sqrt y\,\log^2 y}{8\pi}\quad(y\ge599).
\]
It implies \(\theta(y)\le1.1y\) there since \(\max_{y>0}\log^2(y)/\sqrt y=16/e^2\) on \(y\ge1\). For every \(y\ge0\), \(\theta(y)\le3y\) is elementary: if \(k=\lceil n/2\rceil\), primes \(k<p\le n\) divide \(\binom{2k}{k}\), hence \(\theta(n)\le\theta(k)+2k\log2\); induction gives \(\theta(n)\le4n\log2\) for integers \(n\ge3\), checking \(n=1,2\) directly. Extend to reals by flooring.

Write
\[
 \frac{X^2/2-A(X)}{X^{3/2}}=\frac23+S(\log X)+e(X),\qquad
 S(t)=\sum_\rho\frac{e^{i\gamma t}}{\rho(\rho+1)}
\]
on RH. The integrated von Mangoldt explicit formula has remainder at most \(30X\) for \(X\ge2\): the linear term has coefficient \(\log(2\pi)\), the bounded constant is \(\pm\zeta'(-1)/\zeta(-1)\) (absolute value less than 10 by the functional equation and the series at 2), and the trivial-zero tail is bounded by \(\sum_{j\ge1}X^{1-2j}/(2j(2j-1))\). To remove prime powers use \(\int_0^X\theta(u^{1/k})\,du\) for each \(k\ge2\). The estimates above give:
- square layer error from \(2X^{3/2}/3\): at most \(4\cdot10^8+0.008X^{5/4}\log^2X\), splitting at \(599^2\);
- cube layer: at most \(3\cdot10^{11}+0.825X^{4/3}\), splitting at \(599^3\);
- fourth power: at most \(3X^{5/4}\);
- all higher powers together: at most \(3\log_2 X\,X^{6/5}\), since no \(k>\log_2 X\) occurs.

Thus \(|e(X)|<0.00013\) for \(X\ge10^{24}\), by substitution in the normalized bound. Each term in that bound is decreasing there; at the cutoff its four main terms are less than \(0.0000245,0.0000825+10^{-20},0.0000031,0.0000152\), with the displayed constants and \(30X\) negligible at the same precision.

Take \(r=5/4\), \(z=\sqrt r\). Exactly
\[
 \frac{A(rX)-r^2 A(X)}{r^{3/2}X^{3/2}}
 =z[2/3+S(\log X)+e(X)]-[2/3+S(\log(rX))+e(rX)].
\]
The inherited certificate gives the lower bound \(0.000574\) before \(e\). The remainder costs at most \((1+z)0.00013<0.0002756\). In particular,
\[
 A(5X/4)-\frac{25}{16}A(X)>0.00029\,(5/4)^{3/2}X^{3/2}\qquad (X\ge10^{24}).
\]
At the requested knot this proves \(A(p)>(25/16)A(4p/5)\) for every prime \(p\ge(5/4)10^{24}\). As in the inherited sign test the arithmetic version is a comparison of integer products: the exponents after multiplying by 16 are \(9q-4p\) on primes \(q\le4p/5\) and \(16(p-q)\) above \(4p/5\). The square-prime term pays for all omitted zero phases and the explicit finite-height remainder. No computation across prime knots up to the cutoff and no extrapolation from their observed signs was used.

## 2. Why signed fourth moments do not prove vanishing

From the actual Hurwitz 24-cell take its eight coordinate units and the sixteen vectors \((\pm1,\pm1,\pm1,\pm1)/2\). Write \(v=x_1+i x_2\). The signed fourth moment \(\sum\Re(v^4)\) vanishes: the four axes in that plane contribute \(+4\), and the sixteen half-corners contribute \(-4\). But
\[
 \sum_{\rm 24\ vertices}\bigl(\Im(v^2)\bigr)^2=4 .
\]
It is zero at the coordinate units and \(1/4\) at each half-corner. This finite control is the exact Pythagorean distinction between canceling the real fourth harmonic and forcing the transverse quadratic leg to be zero. In the [reciprocal zero quartic](rh_prime_area_dilation_hausdorff_20261208.md) that leg is \(\Im(1/[\rho(1-\rho)])\). Its squared sum does vanish from the verified RH input, zero by zero, but the 24-cell calculation explains why a signed fourth-harmonic cancellation by itself cannot establish that conclusion. An independent route would still have to prove the prime sign or lift that harmonic cancellation to a nonnegative defect identity.
