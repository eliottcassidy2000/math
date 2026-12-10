# One five-tap rectangle has distance five over every field

The single integer convolution stencil
\[
 F=(1+X^4)(1+Y^8)+XY
\]
has exact distance **five over every field**, not just over fields of one characteristic. Thus a four-corner stencil plus one interior site can retain all five taps as guaranteed distance in unchanged integral coordinates.

A hypothetical word of weight at most four must, by the Newton edge normal argument, have exactly four terms. Remove its overall monomial. The result must be a rectangle
\[
 G=a+bX^u+cY^v+dX^uY^v,\qquad u,v>0,\quad abcd\ne0 .
\]
No vertical or horizontal factor divides $F$: the coefficient of the linear term in either variable is the other variable, coprime to the constant coefficient on that axis. So removing a monomial loses no divisibility.

**Characteristic two.** The Euler derivation $X\partial_X+Y\partial_Y$ kills $F$. It must kill $G$, since otherwise it gives a multiple with at most three taps. Thus both exponents are even. $F$ is squarefree because $F_X=Y$ is coprime to $F$. Over the algebraic closure one can take a square root, maintaining divisibility and the rectangular shape. Descent gives a contradiction.

**Odd characteristic or characteristic zero.** In either variable the degree $m$ of the stencil is a power of two, hence nonzero in the field. Write the stencil as $F=A(1+Y^m)+XY$ with $A=1+X^M$, for $(M,m)=(4,8)$ or $(8,4)$ after possibly exchanging axes. Then
\[
 F-\frac Ym F_Y=A+\frac{m-1}{m}XY.
\]
Over the field of rational functions in $X$, $F$ and $F_Y$ are coprime. If $m-1=0$ the displayed combination is a nonzero constant; otherwise a common factor would force $Y=-mA/((m-1)X)$, which is not identically a root of $F_Y$ (substitution gives a nonzero constant times $A^m$ plus $X^m$ after clearing denominators). Together with absence of vertical factors this proves $\gcd(F,F_Y)=1$ in the polynomial ring, and likewise $\gcd(F,F_X)=1$. In particular $F$ is squarefree.

In odd characteristic remove all common Frobenius powers from $G$. If exactly one of $u,v$ were divisible by the characteristic, one partial derivative of $G$ would be zero. Writing $G=FH$ and differentiating in that variable would show $F\mid H$ by the preceding gcd. The *other* derivative of $G$ would then be a multiple of $F$, but it has at most two taps. Thus $u,v$ are both nonzero in the field. They are automatically nonzero in characteristic zero.

**A smooth critical point kills the rectangle.** Choose the order of axes so that $m-1\ne0$; the two choices have $m-1=3$ and $7$, so one works in every odd characteristic. Put $y(x)=-mA(x)/((m-1)x)$. The equation $F_Y(x,y(x))=0$ reduces to
\[
 R(x)=x^m+C(1+x^M)^m=0,\qquad C\ne0 .
\]
Its roots are nonzero and avoid $A=0$. At any repeated root, comparing logarithmic derivatives of $x^m$ and $A^m$ gives $(M-1)x^M=1$. There are at most $M$ such roots, and they have multiplicity exactly two: the derivative of their logarithmic derivative difference is nonzero because $m,M,x$ are units and $M-1$ is nonzero whenever such a root exists. More than two is impossible in odd characteristic or characteristic zero. Since $\deg R=mM>2M$, a simple root $x_0$ exists. At $(x_0,y(x_0))$ both coordinates are nonzero, $F=F_Y=0$, and $F_X\ne0$: along the substituted curve $F= (y/m)F_Y$, whose derivative is nonzero at that simple root, and the chain rule there gives $F_X$.

If $F\mid G$, then at this point $G=G_Y=0$. Since $v$ and the second coordinate are nonzero, the derivative forces $c+dx_0^u=0$, and the word forces $a+bx_0^u=0$. Thus $ad=bc$. This factors $G$ into a polynomial in just $X$ times one in just $Y$, impossible for a multiple of $F$ with no such factors.

The stencil itself realizes weight five. Its finite restriction to any $r$ input sites uses only five inputs per output, and choosing a square input patch gives $r+O(\sqrt r)$ outputs with the same matrix entries over all characteristics. The gain is over the four exposed corners of this support, not over arbitrary five-vertex planar stencils.

Related: [the characteristic-specific rectangle argument](slack_seminar_rectangle_interior_fifth_tap_20261210.md).
