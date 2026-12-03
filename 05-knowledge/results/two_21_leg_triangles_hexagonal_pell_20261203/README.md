# Two 21-leg triangles: triangular interlacing, the ratio eleven, and a Pell splice

The triangles \((21,220,221)\) and \((21,20,29)\) are not an accidental pair. They are the two primitive right triangles with odd leg 21. The smaller one comes from **two consecutive hexagonal numbers**; the larger uses the **complementary triangular rail**. The integer relation \(220/20=11\) exposes the same divisor 15 as the Moore trace test.

## 1. The two factorizations of 21

For a primitive integer triangle with odd leg \(t\), write \(t=uv\), where \(u<v\) are odd and coprime. This is Euclid's parametrization with parameters \((v+u)/2,(v-u)/2\); its even leg and hypotenuse are
\[
 b=\frac{v^2-u^2}{2},\qquad c=\frac{v^2+u^2}{2}.
\]
Equivalently \(c-b=u^2,\ c+b=v^2\). Write \(T_j=j(j+1)/2\), \(x=T_{(u-1)/2}\), \(y=T_{(v-1)/2}\). Then
\[
 b=4(y-x),\qquad c=4(y+x)+1 .
\]
This turns pairs of primitive triangle sides into the sum and difference of two triangular numbers. See [Conrad's note](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/pythagtriple.pdf) for the classical parametrization.

For \(21\) the only splits are \(1\cdot21\) and \(3\cdot7\). They give
\[
 (x,y)=(0,55)=(T_0,T_{10})\implies(21,220,221),
 \qquad
 (x,y)=(1,6)=(T_1,T_3)\implies(21,20,29).
\]
In the sine/cosine geometry the angle opposite 21 has half-angle tangents \(1/21\) and \(3/7\), a factor of **9** apart even though the odd leg stays fixed. This agrees with the [earlier rational-circle coordinates](../chanpak_49_443_half_lattice_angular_rails_20261203/).

Hexagonal numbers are \(H_k=T_{2k-1}\); the even-indexed triangular numbers sit between them with \(T_{2k}-H_k=2k\) and \(H_{k+1}-T_{2k}=2k+1\). Thus \(H_1=1,H_2=6\) are literally the two inputs of the small triangle and \(H_5=45<T_{10}=55<H_6=66\) locates the large triangle's positive input on the other rail. The shared leg \(21=T_6\) is also on that other rail, between \(H_3=15\) and \(H_4=28\).

Both even legs are tetrahedral: \(20=\binom63=\sum_{j=1}^4T_j\), and \(220=\binom{12}3=\sum_{j=1}^{10}T_j\). In the second case there is an especially tight reason for the numerical meeting: \(\sum_{j=1}^mT_j/T_m=(m+2)/3\), so \(m=10\) is the unique positive index giving exactly four times the matching triangular layer. This is an identity of the two figurate sequences, not a Pollock coverage result.

## 2. The two families and the common divisor 15

For odd \(r\ge3\), take the triangle with Euclid parameters \((r,2)\):
\[
 (t,b,c)=(r^2-4,\,4r,\,r^2+4).
\]
The triangular inputs are \(T_{(r-3)/2}\) and \(T_{(r+1)/2}\), at distance two in their indices. If \(r\equiv1\bmod4\), these are consecutive hexagonal numbers; if \(r\equiv3\bmod4\), these are consecutive terms of the complementary even-indexed rail (allowing \(T_0\) at \(r=3\)). At \(r=4k+1\) the hexagonal formulas take the particularly simple form
\[
 r=H_{k+1}-H_k,\qquad \frac{c-1}{4}=H_{k+1}+H_k.
\]
The first is \(k=1\), producing \((21,20,29)\). More generally 21 is the least odd leg with two **positive** hexagonal inputs: one needs coprime distinct factors both \(3\bmod4\), and the least pair is \(3,7\).

Compare with the adjacent-parameter triangle at the **same** odd leg \(t=r^2-4\): its even leg is \(B=(t^2-1)/2\). The ratio is
\[
 \frac{B}{b}=\frac{(r^2-3)(r^2-5)}{8r}.
\]
The numerator is always divisible by 8 for odd \(r\), and modulo \(r\) it is 15. Consequently **\(B/b\) is an integer exactly when \(r\mid15\)**. For \(r\ge3\) the three cases are \(3,5,15\), with ratios \(1,11,407\). In the consecutive-hexagonal branch \(r\equiv1\bmod4\), the only case is \(r=5\). Thus \(220=11\cdot20\) is the **unique whole-number ratio** in that branch, not just a coincidence among the first few values.

This is the same divisor test as for odd integral Moore eigenvalue gap \(r\). With \(d=(r^2+3)/4\), the [Moore multiplicity test](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) requires
\[
 \frac{d(d-2)}{r}
 =\frac{(r^2+3)(r^2-5)}{16r}\in\mathbb Z.
\]
The two numerators differ by which sign goes with the 3, and share the factor \(r^2-5\). This is a geometric restatement of the arithmetic filter, not an independent sufficiency test for existence. There is even a sum-and-difference version:
\[
 r=T_{(r+1)/2}-T_{(r-3)/2},\qquad
 d=T_{(r+1)/2}+T_{(r-3)/2}.
\]
For Hoffman–Singleton this says \(5=6-1,\ 7=6+1\), using consecutive hexagonal numbers. For the degree-57 candidate it says \(15=36-21,\ 57=36+21\), using consecutive terms of the *other* triangular rail. Thus the input 21 appears again in an exact spectral-parameter relation, not as a tournament-path count.

## 3. A splice at the integer 221

The hypotenuse \(C(t)=(t^2+1)/2\) of the adjacent family can also be the odd leg \(r^2-4\) of the \((r,2)\) family. The condition is
\[
 C(t)=r^2-4 \iff t^2-2r^2=-9.
\]
Modulo three forces \(3\mid t,r\); dividing by nine gives the negative Pell equation. Its positive solutions are generated from \((t,r)=(3,3)\) by \((t,r)\mapsto(3t+4r,2t+3r)\), or by \(t+r\sqrt2=3(1+\sqrt2)^{2j+1}\). The first splices are at \(5,221,7565,\ldots\). In particular the start \(C(3)=5\) splices to \((5,12,13)\); the next is
\[
 (21,220,221)\longrightarrow(221,60,229),
\]
where the second triangle uses Euclid parameters \((15,2)\), the degree-57 candidate's spectral gap. The Pell chain goes past 15 after this step; it does not say whether the associated Moore graph exists.

The [replay](audit.js) checks the two 21-leg triples, the figurate identities, the first Pell splices, and the integral-transferral table. See also the [square-rail and quotient tests](../chanpak_square_rail_moore_nested_quotients_20261203/) for the difference between such parameter tests and actual neighbor assignments.
