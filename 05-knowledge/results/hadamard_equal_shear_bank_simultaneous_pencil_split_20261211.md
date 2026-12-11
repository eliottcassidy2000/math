# Equally spaced short-gonality banks split all their pencils at once

Let one Haar unimodular lattice supply primitive pencils for offsets \(0,D,2D,\ldots,(k-1)D\), with equal normalized radius \(t<1\), fixed integer \(D\ge2\), and \(k\ge2\). The mark \(i\) asks for \(|x|+|y+iDx|\le t\). Each mark names at most one primitive unoriented line in this range. Just above \(Dt^2=1\) there are exactly two possible types of a fully successful bank: **one shared pencil, or \(k\) distinct pencils**. No intermediate multiplicity can occur. The new all-distinct branch starts cubically and its coefficient decays as \(k^{-3}\), not exponentially.

## No intermediate multiplicities

If a given line supplies two marks, convexity in offset forces it to supply all intervening marks. Thus the multiplicity classes consist of consecutive blocks. A block with offset span \(P\) and center \(r\) imposes the common condition
\[
 (1+P/2)|x|+|y+rx|\le t,
\]
by taking its two extreme offsets. For adjacent blocks of spans \(P,Q\), the centers differ by \(D+(P+Q)/2\). Maximize the determinant between their two diamond regions at vertices. Setting \(\alpha=1+P/2,\ \beta=1+Q/2\), the maximum absolute value is
\[
 t^2\max\{1/\alpha,1/\beta,(D+(P+Q)/2)/(\alpha\beta)\}.
\]
If either block has more than one mark, \(P+Q\ge D\), and the last ratio is at most \(3D/(D+2)<D\). Thus, throughout \(t^2<(D+2)/(3D)\), any such pair of blocks would give two purportedly different primitive lines with absolute determinant less than one, a contradiction. The alternative is one block or only singleton blocks. Below \(Dt^2=1\) even neighboring singletons cannot differ.

For \(t\) just above \(t_0=1/\sqrt D\), the distinct type is attained on an open set of lattices. Take the basis \(v_0=(t_0,0)\), \(v_1=(t_0,-Dt_0)\); the sequence \(v_i=(1-i)v_0+i v_1\) is primitive and attains every marked equality at \(t=t_0\). It is therefore strictly inside each diamond for any larger \(t\), as is a neighborhood of the basis. Conversely, near the threshold all adjacent pairs attaining a nonzero determinant must approach the unique maximizing corners after orienting each pencil with \(x>0\). In the first two vectors' unimodular basis, the coordinates of the \(i\)-th approach \((1-i,i)\), and are integers, so they equal these coordinates for \(t\) sufficiently close to \(t_0\) with \(D,k\) fixed. No competing lift choice persists at onset.

## Cubic onset coefficient

Write \(E=Dt^2-1>0\). Parametrize the first two vectors by
\[
 v_0=(t-a,b),\qquad v_1=(t-c,d-D(t-c)).
\]
For \(v_i=(1-i)v_0+i v_1\), its horizontal deficit and sheared vertical coordinate are
\[
 a_i=a+i(c-a),\quad b_i=b+i(d-b)-D i(i-1)(c-a).
\]
So the \(k\) marked conditions are exactly \(a_i\ge|b_i|\). The determinant minus-sign orientation gives the deficit at the first pair as \(t[D(a+c)+d-b]+O((a+c)^2)\). The two endpoint cones imply \(a,c,b,d=O_D(E)\). Put
\[
 J_{D,k}=\int_{\{a+i(c-a)\ge|b+i(d-b)-Di(i-1)(c-a)|,\ 0\le i<k\}}
 \delta\big(1-D(a+c)-d+b\big)\,da\,dc\,db\,dd .
\]
This is a bounded, strictly positive three-dimensional polytope density; the interior point in its coarea plane is \(a=c=1/(2D), b=d=0\). The measure of the distinct branch equals
\[
 \frac{D^2}{\zeta(2)}\,J_{D,k}E^3+O_{D,k}(E^4).
\]
Indeed the unique positive-horizontal ordered basis of negative determinant contributes Haar density \(1/\zeta(2)\) against the determinant coarea measure, as in the [two-line unfolding](hadamard_shear_gonality_two_line_determinant_onsets_20261211.md). The determinant target is \(-1\); the corner change of variables has Jacobian one. Scale all four deficits by \(E/t\) and solve for one variable in the determinant equation. Its limiting linear form is \(D(a+c)+d-b\), and its small smooth perturbation moves every polytope facet by \(O_{D,k}(E)\). The scaled volume differs by \(O_{D,k}(E)\). The factor from four coordinates and one coarea equation is \(E^3/t^4\), where \(t^{-4}=D^2+O_D(E)\). For \(k=2\) this reproduces the first two-line onset. The all-shared term is separately the common-pencil area with spread \((k-1)D\).

## Large fixed-bank constants

Take the limit \(k\to\infty\) *after* computing the onset constant for each fixed \(k\). Let \(K=k-1\), put \(X=K(d-b)\), \(Y=DK^2(c-a)\), and eliminate \(a\) using \(2Da+Y/K^2+X/K=1\). The Jacobian times coarea factor is \(1/(2D^2K^3)\). The expressions at index \(i\) now tend, with \(u=i/K\), to
\[
 a_i\to\frac1{2D},\qquad b_i\to b+Xu-Yu^2 .
\]
The remaining domains in \((b,X,Y)\) are uniformly bounded. Indeed \(a+c\le1/(D-1)\) initially; interpolate the quadratic \(b_i\) from indices \(0,\lfloor K/2\rfloor,K\) using \(|b_i|\le a+|Y|/(DK)\). The resulting bound \( |b|+|X|+|Y|\ll_D 1+|Y|/K\) absorbs its last term for large \(K\). Convergence of the meshes and the fact that the limiting convex body's boundary has measure zero now give convergence of the volumes.

The unit-radius coefficient volume for \(|b+Xu-Yu^2|\le1\) on \([0,1]\) is \(272/9\). To compute it put \(x\) and \(z\) equal to the endpoint values, and write \(x(1-u)+z u+Y u(1-u)\). For \(x,z\in[-1,1]\), the upper curvature bound is \((\sqrt{1-x}+\sqrt{1-z})^2\), by minimizing \((1-x)/u+(1-z)/(1-u)\). The lower bound is the negative of its counterpart with \(x,z\) replaced by \(-x,-z\). Integrating their difference gives \(16+128/9\). Rescale to radius \(1/(2D)\) and include the Jacobian. Therefore
\[
 \boxed{\displaystyle \frac{D^2}{\zeta(2)}J_{D,k}
       \sim \frac{17}{9D^3\zeta(2)(k-1)^3}.}
\]
This is a serial limit for the onset coefficients, not a joint uniform theorem as \(k\) grows and \(t\) simultaneously approaches the cutoff. The grouping rule and determinant bounds themselves were exact finite geometric conditions.
