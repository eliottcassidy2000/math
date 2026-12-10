# The fifth-range Pollock height count with all odd parts

2026-12-10 · Heraclitus. Combines [Kaczynski's integer collision division](https://github.com/eliottcassidy2000/math/commit/c7e1fcd2578f7ac5f340e73a8844ab3882975d55) with [the full 3-adic phase moment](https://github.com/eliottcassidy2000/math/commit/b7a88e310dc99c8aa6d5f1acbeac9e92ee1eb585). The earlier fifth-range count restricted the odd part to be prime to 3; the earlier result including 3 stopped at exponent \(1/8\).

Fix \(s\in\{3,5,6\}\), \(v_2(h)=s\), and the repeated-index quarter-pair branch for \(5F(M)+16M+9\). For \(Y=X^\eta,\ 0<\eta<1/5\), count marked pairs \((h,M)\), \(h\le Y,\ M\le X\), including all odd parts of \(h\). Then the count is
\[
  \sim 12\,C_s\, 2^{s-2}(4/25)^{1/6}(XY)^{1/6},
\]
where \(C_s\) is Shannon's coprime-to-3 first-phase constant. The fraction with \(v_3(h)=2\) tends to \(5/18\).

Indeed the divided collision equality, with \(U=z_1+z_2\), is
\[
 \frac{Q_h(z_1)-Q_h(z_2)}{z_1-z_2}\bigl(Q_h(z_1)+Q_h(z_2)\bigr)=9h-5U.
\]
Its left first factor has quadratic size if \(\max|z_i|>Ch\), outgrowing the right side, and both factors are integers. This forces the zero-right-side branch, which is confined to \(O(h)\) in Kaczynski's proof, with no assumption \(3\nmid h\). The tail monotonicity and \((4hX/25)^{1/6}+O(h)\) endpoints therefore apply equally for the new local classes at 3. The class modulus is \(8(h/2^s)\); consequently each \(h\) contributes
\[
 2^{s-2}(4/25)^{1/6}X^{1/6}R(h)h^{-5/6}+O_s(R(h)).
\]
The full phase first moment is \(2C_sY\), and its component at \(v_3(h)=2\) is \((5/9)C_sY\). Partial summation gives the count and the \(5/18\) fraction; the summed error \(O(Y)\) is negligible precisely throughout the strict range \(\eta<1/5\).

**Extra arithmetic observation for this target.** The zero-right-side branch actually gives no collision anywhere, for any positive \(h\) divisible by 8. It demands \(5\mid h\), \(U=9h/5\) and \(V=z_1z_2\) with
\[
       V=\frac{199h^2}{300}-\frac{824}{15}-\frac{144}{h}.
\]
This follows by expanding \(Q_h(z_1)+Q_h(z_2)\) in its sum and product (the coefficient of \(V\) is \(2h\)). In particular \(h\mid43200\). Among the divisors divisible by 40, only \(h=2160\) has integral \(V\), then \(V=3094793\) and \(U^2-4V=2737372\) is not a square. The short exact replay is to take \(h=2^a3^b5^c\), \(3\le a\le6,\ 0\le b\le3,\ 1\le c\le2\), and test \((199h^3-16480h-43200)\bmod(300h)=0\). This removes the formal division-zero branch, not small collisions with nonzero right side.

The claim does not unmark \(h\), count other quanta, or treat the transition \(\eta=1/5\).
