# An exact rational fourth-knot test for the GRH of a whole Dirichlet orbit

The seminar's [unsmoothed fourth-power comparator](riemann_one_sided_every_square_integer_mobius_comparator_20261210.md) has a character-valued counterpart. All complex character arithmetic and unknown \(L(2,\chi)\) constants can be removed from the actual comparator by keeping the rational coordinates of a cyclotomic field. The result tests **every Galois conjugate of a fixed character together**. It is not a rationalization of the test for just one chosen complex embedding.

Fix a Dirichlet character \(\chi\) of order \(h\), write \(K=\mathbf Q(\zeta_h)\), and use any fixed rational basis of \(K\). Put
\[
w_\chi(n)=\frac{1}{n^2}\prod_{p^2\mid n}(1-p^2\chi(p)),
\]
and at \(N=m^4\) compute the finite element
\[
V_N=\left(\sum_{d\le N}\frac{\chi(d)}{d^2}\right)
       \left(\sum_{n\le N} w_\chi(n)\right)-\sum_{n\le N}\frac1{n^2}.
\]
If \(v_j(N)\) are its rational coordinates, form the nonnegative rational number
\[
\mathcal Q_N=\sum_j v_j(N)^2 .
\]
Then **GRH for all Galois conjugates of \(\chi\)** is equivalent to the single upper bound
\[
\mathcal Q_{m^4}=O_\epsilon(m^{-6+\epsilon})\quad\text{for every }\epsilon>0.
\]
All operations at a knot are finite rational operations; one may clear denominators on both sides of a proposed bound. This criterion uses squared coordinate error, so its single-sided form does not assume any sign or rule out a real zero by a sign argument.

## Individual complex tail criterion

For any embedding of \(K\), regard \(\chi\) as its complex character. Expanding the product shows
\[
w_\chi(n)=\sum_{d^2k=n}\frac{\mu(d)\chi(d)}{d^2k^2},\qquad
\sum_nw_\chi(n)=\frac{\zeta(2)}{L(2,\chi)} .
\]
Let \(S_\chi(X)=\sum_{n>X}w_\chi(n)\). Under GRH the standard conditional twisted Mertens estimate \(\sum_{d\le y}\mu(d)\chi(d)=O_\epsilon(y^{1/2+\epsilon})\) gives \(S_\chi(X)=O_\epsilon(X^{-3/4+\epsilon})\): sum the inner Möbius tail at \(\sqrt{X/k}\) against \(k^{-2}\); the part \(k>X\) is \(O(X^{-1})\). Conversely the Mellin continuation of the tail in \(X\) is
\[
\int_1^\infty S_\chi(X)X^{z-1}\,dX
= \frac{1}{z}\left(\frac{\zeta(2-z)}{L(2-2z,\chi)}
                       -\frac{\zeta(2)}{L(2,\chi)}\right)
\]
in its initial region and then by continuation. A zero \(\rho\) with \(\Re\rho>1/2\) gives an uncanceled pole at \(z=1-\rho/2\), whose real part is below \(3/4\); the numerator is nonzero there by the Euler product. The estimate excludes these poles. For complex characters the functional equation and complex conjugation reflect zeros within a given character via \(\rho\mapsto1-\overline\rho\); conductors lost on passing to an imprimitive character add only boundary Euler factors and do not affect the critical strip.

Fourth powers suffice since for \(0<H\le X\)
\[
\sum_{X<n\le X+H}|w_\chi(n)|\ll H X^{-3/2}+X^{-1}\log(2X).
\]
For each \(k\), admissible \(d\) form a window of length \(O(H/\sqrt{Xk})\), with weight at most \(1/(Xk)\). Sum this and the one-point endpoint cost over \(k\le X+H\). Thus a fourth-power threshold transfers to all \(X\) at the same scale, and the converse applies.

## Remove the constants across all embeddings at once

In any embedding, \(\sum_{d\le N}\chi(d)/d^2=L(2,\chi)+O(N^{-1})\) and \(\sum_{n\le N}1/n^2=\zeta(2)+O(N^{-1})\). Since the partial \(w_\chi\) sums are absolutely bounded,
\[
V_N=-L(2,\chi) S_\chi(N)+O(N^{-1}).
\]
The nonvanishing factor \(L(2,\chi)\) is now only in the proof, not the comparator. Under all field embeddings these equalities test every conjugate character. The vector of embeddings and the vector of fixed rational-basis coordinates determine each other by an invertible constant matrix. Therefore simultaneous bounds of size \(m^{-3+\epsilon}\) are equivalent to the stated squared-norm bound, after rescaling \(\epsilon\). A one-dimensional real character reduces to the ordinary scalar rational comparator, while the higher-dimensional test retains all arithmetic perspectives rather than hiding potential cancellations in a trace.


## Any fixed power gate, with only \(O(m^2)\) rational summands

The same cyclotomic norm test works for every fixed integer \(\ell\ge2\). Replace \(w_\chi(n)\) by
\[
w_{\ell,\chi}(n)=n^{-\ell}\prod_{p^\ell\mid n}(1-\chi(p)p^{\ell^2-\ell}),
\]
replace the exponent two by \(\ell\) in the two normalizing sums, and use knots \(N=m^{2\ell}\). The Dirichlet quotient in the tail becomes \(\zeta(\ell-z)/L(\ell-\ell z,\chi)\), with uncanceled right-hand zeros at \(z=1-\rho/\ell\). Under GRH, the same convolution and twisted-Mertens proof bounds the tail by \(X^{-1+1/(2\ell)+\epsilon}\). In an interval \((X,X+H]\), at fixed \(k\) there are \(O(1+HX^{1/\ell-1}k^{-1/\ell})\) possibilities for \(d\) in \(d^\ell k\), each of weight at most \(1/(Xk^{\ell-1})\). Summing gives \(O(X^{-1}\log(2X)+HX^{1/\ell-2})\), enough for these knots. The squared rational norm threshold is therefore \(O_\epsilon(m^{-4\ell+2+\epsilon})\).

Moreover the huge marked knot does not require proportionally huge sums. Let \(M=m^2\) and precompute \(H_j^{(\ell)}=\sum_{k\le j}k^{-\ell}\) up to \(j=M\). The grouped gate count is
\[
\sum_{n\le N}w_{\ell,\chi}(n)
=\sum_{d\le M}\frac{\mu(d)\chi(d)}{d^\ell}\,
H_{\lfloor N/d^\ell\rfloor}^{(\ell)}.
\]
Whenever \(J>M\), replace \(H_J^{(\ell)}\) by the rational value
\[
H_M^{(\ell)}+\frac{M^{1-\ell}-J^{1-\ell}}{\ell-1}.
\]
Integral comparison gives a uniform \(O(M^{-\ell})\) error; absolute summability of the outside \(d^{-\ell}\) weights makes the total error of the same order. Use \(H_M^{(\ell)}+M^{1-\ell}/(\ell-1)\) for \(\zeta(\ell)\). For a nonprincipal character, truncate the periodic zero-mean series for \(L(\ell,\chi)\) at \(M\), with \(O(M^{-\ell})\) tail by summation by parts. For the trivial conductor use the same rational zeta approximation. These replacements change \(V_N\) by \(O(m^{-2\ell})\) in each embedding, below the individual error threshold \(m^{-(2\ell-1)}\), and hence preserve the norm criterion. This gives a finite exact rational arithmetic test with \(O(m^2)\) summands for any fixed gate power and character, without a claim about the bit lengths of its denominators.
