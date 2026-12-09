# Cubic gaps must actually be quadratic in the row width

The [drift theorem](GAP_SLOPES.md) only sees the leading fractional phase. For cubes the exact next coordinate rules out **every** finite limiting gap ratio. This stronger result is proved for any positive integer stride, with the blocks still on the common lattice.

Use the previous \(M=n(n+g+1)\), and write \(x=3M+g+j\) for an integer candidate. Both cubic moments simplify in this coordinate:
\[
 L_2=gM,\qquad L_3=\frac{M}{2}(M+g+2g^2).
\]
Substitution into \(x^3-3Mx^2-3gMx-L_3=0\) gives the exact inverse ledger
\[
 (1-18j)M^2-\bigl(4g^2+(18j-1)g+12j^2\bigr)M-2(g+j)^3=0.
\]
The discriminant in M collapses to
\[
 D_j(g)=16g^4+(1-12j(j+1))g^2+8j^3.
\]
In particular it is even in g as a polynomial: the \(g^3\) and g terms cancel exactly. Here D must be a nonnegative square, and the resulting M must be the specific product \(n(n+g+1)\), not just an arbitrary root. This mirrors the square-gap Pell ledger but replaces the second quadratic lane by a quartic.

## Two missing levels and a gap bound without asymptotics

The undiscriminated equation in the equivalent form
\[
 (18j-1)M^2+(4g^2+(18j-1)g+12j^2)M+2(g+j)^3=0
\]
excludes every \(j\ge1\). At \(j=0\) the discriminant is \(g^2(16g^2+1)\), not a square for g>0, and g=0 forces M=0. At \(j=-1\) the discriminant is \(16g^4+g^2-8\), strictly between \((4g^2)^2\) and \((4g^2+1)^2\) for \(g\ge3\); for g≤1 the necessary \(g+j=x-3M>0\) fails, and for g=2 the discriminant is 252. So every genuine positive solution has \(t=-j\ge2\).

Set \(s=-3t(t-1)/2\), an integer. Completing the square gives
\[
 D_{-t}(g)=(4g^2+s)^2+g^2-s^2-8t^3 .
\]
If \(g^2>s^2+8t^3\), the displayed remainder is positive and strictly less than the gap to the next square (the difference is \(7g^2+(s+1)^2+8t^3>0\)); the base \(4g^2+s\) is then positive. Hence
\[
 g^2\le s^2+8t^3\le\frac{73}{16}t^4 .
\]
For the last bound use t≥2: \(\frac94(1-1/t)^2+8/t\) is decreasing on \(t\ge2\). On the other side the original cubic equation gives, with \(y=x-3M=g-t>0\),
\[
 t=\frac{g\,y}{x}-\frac{L_3}{x^2}<\frac{g^2}{3M}<\frac{g}{3n}.
\]
Together they prove the absolute bound
\[
 \boxed{\displaystyle g>\frac{36}{\sqrt{73}}\,n^2.}
\]
In particular no unbounded cubic family can use a merely linear gap, even at one of the ratios permitted by the first drift approximation. This is a necessary bound, not a nonexistence theorem for all gaps. For fixed n≥2, separately, the smooth cubic in [the previous note](GAP_SLOPES.md) puts fixed-stride-normalized integral candidates under the usual Siegel finiteness theorem; it gives no uniform control as n varies.

The reason the two attachments diverge is now precise. A free symmetric cube pair changes by a selectable multiple of a **difference of squares**, which admits a primitive infinite family. Here both blocks must sit in one lattice order. The reflected moments make the quartic discriminant land just *between* squares when the gap is too small. The first residue match is not sufficient; the sign and absolute size of the remainder are essential.
