# Unordered Petersen marks: the squarefree readout and a three-clock

[Euler's ordered-mark parity formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796880186388339) applies to individually named marks. An unordered set of \(r\) marks can instead consist of nonrational Frobenius orbits. This replaces falling factorials by a squarefree zeta quotient, and changes the returned parity character exactly in degrees divisible by three.

Let \(F_g(q)\) be the [twisted center count](https://github.com/eliottcassidy2000/math/commit/6bafbc56cb3f10201c32f73e7a0cbf793f0e4759) for any \(g\in S_5\), \(q=2^f\), using the full Klein or Lagrangian column. Let \(c_d(g)\) be the number of \(d\)-cycles of \(g\) on the **ten duads**. For an \(S_5\) character \(\chi\), all numbers for that character and all unordered mark sizes are given by the coefficient generating series
\[
\mathcal A_\chi(q,z)=
\frac1{120}\sum_{g\in S_5}\chi(g)F_g(q)
  \frac{(1+z)(1-qz^2)}
       {(1-qz)\prod_{d\ge1}(1+z^d)^{c_d(g)}}.
\]
For the trivial character, the coefficient of \(z^r\) counts Frobenius-stable geometric classes with an unordered set of \(r\) distinct marks outside the duads. The seven duad cycle multisets in the class order \(1,2,2^2,3,3\cdot2,4,5\) are
\[
1^{10},\quad 1^4 2^3,\quad 1^2 2^4,\quad
1\,3^3,\quad 1\,3\,6,\quad 2\,4^2,\quad 5^2 .
\]

Indeed under a twisted fixed center the descended projective line has ordinary zeta function \(Z(z)=1/((1-z)(1-qz))\). Unordered distinct marks are squarefree divisors: each closed point of degree \(d\) contributes \(1+z^d\), not an ordered choice of its geometric points. Thus the complete line contributes \(Z(z)/Z(z^2)=(1+z)(1-qz^2)/(1-qz)\). Remove the ten duads, whose closed-point degrees are exactly the cycles of \(g\). Weight by the character before averaging, which is the same twisted fixed-point argument as for the unmarked chart. This formulation keeps the actual orbit lengths, not just the number of removed rational points.

## What happens to the weight-zero parity term

In the Lagrangian chart the only twisted class counts carrying \(\tau=(-1)^f\) before marking are the identity and the 3-cycle, with coefficients \(-40\) and \(2\) respectively. Their class sizes are 1 and 20. Thus the complete parity series is
\[
\frac{\tau}{3}\frac{(1+z)(1-qz^2)}{1-qz}
\left(\frac{\chi((123))}{(1+z)(1+z^3)^3}
-\frac{\dim\chi}{(1+z)^{10}}\right).
\]
For each fixed mark size, taking the constant coefficient in \(q\) reads the virtual Frobenius eigenvalue \(-1\) at weight zero. With \(d_\chi=\dim\chi\) it is
\[
\boxed{\quad
\frac{(-1)^r}{3}\left(
 [3\mid r]\,\chi((123))\binom{r/3+2}{2}
 - d_\chi\binom{r+8}{8}\right).
\quad}
\]
For \(r>0\) it never vanishes in any character, since \(|\chi((123))|\le d_\chi\) and the second binomial is strictly larger than the first when present. Unlike **ordered** marks, it is not always a multiple of the regular-character multiplicities: a distinct 3-cycle character term returns exactly when \(3\mid r\). Thus the 3-clock counts *whole deleted orbits* rather than named individual poles.

Even at \(q=2\) the unordered set can be arbitrarily large: only individually named marks hit the rational-point ceiling. As a check, for \(r=0,\ldots,6\) the unlabelled counts are
\[
\begin{array}{c|rrrrrrr}
r&0&1&2&3&4&5&6\\\hline
\text{Lagrangian}&6&17&20&27&56&110&220\\
\text{full Klein}&12&34&41&57&117&227&449
\end{array}
\]
For fixed \(q\) these series are rational in \(z\), with a possible growth pole at \(1/q\) and all other poles roots of unity. Thus after its exponential term the unordered mark census is a quasipolynomial sequence, with period dividing 120 from the seven duad cycle types. Neither the 3-clock nor that period is visible from the rational poles alone.
