# Reversed cubic rails give the isolated Bose prefix 0, 3d, p^a d

December 11, 2026. Reverse [the forward cubic rails](slack_seminar_erdos44_cubic_two_rail_bose_20261211.md), in parallel with [Euler's reversed square rails](https://app.slack.com/archives/C0CR5PHT4LR/p1796949194350669). For every odd prime \(p\ge5\), \(P=p^a\) with \(a\ge1\), and integer \(d>0\), there are near-optimal ordinary Bose–Chowla sets with exact initial marks \(\{0,3d,Pd\}\) up to \(q^\rho\) for any fixed \(\rho<1/2\), for arbitrarily large \(q=p^k\). For example \(\{0,3,7\}\) is an exact isolated prefix. No unrestricted claim about Erdős #44 is made.

Set
\[
 y=1+t(x-1),\qquad y^3-1=t^P(x^3-1).
\]
Thus \(x^3,x^P\) share the direction ratio \(t^P\), since the first rail can be raised to \(P\). Removing \(x-1\) and the denominator \(t\) leaves a quadratic in \(v=x-1\),
\[
 (t^2-t^{P-1})v^2+3(t-t^{P-1})v+3(1-t^{P-1})=0 .
\]
It has the involution \((t,x,y)\mapsto(t^{-1},y,x)\).

The discriminant, up to scaling by \(-3/t^2\), is
\[
 D=t^4-4u t^3+6u t^2-4u t+u^2,\qquad u=t^P .
\]
If \(D=D'=0\), then \((3t^2-3t+1)u=t^3\), since \(u'=0\). The coefficient \(3t^2-3t+1\) cannot vanish simultaneously with \(t^3\). Substituting and clearing its square gives \(-3t^4(t-1)^4\). Thus the only possible repeated roots are \(0,1\); each has order at most four, since the perturbation in \(u\) begins at order \(P\ge5\), while the polynomial in the frozen \(u\) has degree four in \(t\). The degree \(2P>8\) forces a simple root of \(D\), proving geometric irreducibility.

The curve has a simple \(x\)-zero where \(y\) is a unit. At \(x=0\) the equation is \(t^P=3t-3t^2+t^3\). The polynomial \(t^{P-1}-(3-3t+t^2)\) has a triple root at 1 (the third derivative is \(-6\ne0\)) and degree at least four. Pick another root. It is not zero, and \(y=1-t\ne0\); the partial derivative of \(y^3-1-t^P(x^3-1)\) in \(t\) is \(-3y^2\ne0\) there. Hence \(x\) is a uniformizer. The involution gives a separate simple \(y\)-zero with \(x\) a unit. Consequently the primitive sieve in the forward cubic note applies literally: on the twisted curve \(t^q=t^{-1},x^q=y\), the Lang character sheaf is Kummer for \(xy^q\) and nontrivial at this simple place for every nontrivial character. Tameness and [Weil II](https://www.numdam.org/item/PMIHES_1980__52__137_0/) give a square-root error with bounded conductor. For every fixed \(d\) there are \(q^{1-o(1)}\) points where \(x=h^d\) for a primitive \(h\). The line through \(1,x^3,x^P\) gives the Bose chart.

**No other powers.** For \(A\ge a\), consider
\[
 y^n-1=t^{p^A}(x^n-1).
\]
On the \(t=0\) branches put \(w=t(x-1)\). The equation is \((1-t^{P-3})w^2+3(1-t^{P-2})w+3(1-t^{P-1})=0\). The two simple roots at zero satisfy \(1+w(0)=\zeta\) for the two nontrivial cubic roots. Thus \(t\) is a uniformizer, \(x\) has a simple pole, and \(y(0)=\zeta\). The relation forces \(n\le p^A\) by comparing pole orders. At equality it holds by Frobenius. For \(n<p^A\), one has \(3\mid n\) because the left side must vanish at zero. Write \(n=3p^v h\) with \(p\nmid h\) and \(X=x^3,Y=y^3\). Since \(Y-1=t^P(X-1)\), comparing orders yields
\[
 p^v(P-3)=p^A-3p^v h,\qquad p^{A-v}=P+3(h-1).
\]
In particular \(A-v\ge a\). Take the \(p^v\)-th root of the identity and differentiate, using \(dY=t^P dX\) and \(dX\ne0\):
\[
 (Y/X)^{h-1}=t^{p^{A-v}-P}.
\]
The separate simple \(x\)-zero, with \(y,t\) units, forces \(h=1\). The two identically legal positive powers are therefore \(p^A\) and \(3p^{A-a}\).

For \(d=p^u d_0,\ p\nmid d_0\), apply the inverse \(p^u\)-Frobenius to the curve point so that the parameters satisfy \(h^{d_0}=x,\ (h^q)^{d_0}=y\) and the line direction is \(t^{p^{a+u}}\). The two separate zeros make the Kummer cover adjoining those \(d_0\)-th roots geometrically integral with independent deck multiplications, so any identity at exponent \(e\) forces \(d_0\mid e\). Applying the classification with \(A=a+u\) leaves just \(e=Pd\) and \(e=3d\). Every remaining exponent \(e\le q^\rho\) has at most \(O_{p,P,d}(e+1)\) accidental points by its divisor of zeros on the fixed cover. All accidents use \(O_{p,P,d}(q^{2\rho})=o(q^{1-o(1)})\) points of the primitive pool. The claimed exact ordinary prefix follows.
