# The three-point Witt slice repair is sharp and has an elliptic count

Let \(F=\mathbf F_{2^m}\), \(m\ge3\) odd. In the [even-rank slice construction](https://github.com/eliottcassidy2000/math/commit/673e3639f03759b3f23789e669dd79875416523d), we need
\[
 h(x)+h(y)\notin\{x(x+y),y(x+y)\}\quad(x\ne y).
\]
[Kaczynski's three-point repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796923844785289) gives existence. Three is the **minimum support size**. After normalizing \(h(0)=1\), every minimum repair has the following form, and there are no others:
\[
 h(1)=b,\quad \operatorname{Tr}(b)=1,\ b\ne1,\quad z=1+b,\qquad
 h(z)=z^2\ \ \text{or}\ \ h(z)=zb
\]
and zero elsewhere outside \(0\); the second choice is allowed exactly when \(\operatorname{Tr}(1/z)=0\). Each such repair has full Boolean degree \(m\). The number of normalized repairs is \((3\cdot2^m-7-a_m)/4\), where \(a_0=2,\ a_1=-1,\ a_m=-a_{m-1}-2a_{m-2}\). For \(m=3,5,7\) the first counts are \(3,25,91\).

[Gauss’s concurrent note](https://github.com/eliottcassidy2000/math/commit/5bf4ced3314add02e0254ae3ed0dd4e5850e4a36) independently obtains the same classification and trace count.

## Classification

If \(h(0)=0\), pairing 0 with any other zero gives a forbidden value; a support of size at most three therefore requires \(h(0)\ne0\). Rescale \(h'(x)=h(tx)/t^2\) with \(t^2=h(0)\), which preserves the pair condition and normalizes \(h'(0)=1\). The pair \((0,1)\) requires \(h(1)=b\notin\{0,1\}\). The pair \((1,1+b)\) forces a third nonzero value at \(z=1+b\), since otherwise \(b=1+z\) is forbidden. Thus every minimum-support candidate has exactly the stated support.

For \(y\) outside that support, the pair \((1,y)\) fails precisely if \(b=1+y\) or \(b=y^2+y\). The former has its unique solution at \(z\). No solution of the latter can be among \(0,1,z\) (at \(z\) it would force \(b^2=0\)). Thus \(\operatorname{Tr}(b)=1\) is necessary and sufficient for those outside pairs.

Put \(c=h(z)\ne0\). The forbidden equality \(c=z(z+y)\) has the unique solution \(y=z+c/z\ne z\); it must be one of \(0,1\). Hence \(c=z^2\) or \(c=z(z+1)=zb\). The other equality \(c=y^2+zy\) has solutions precisely when \(\operatorname{Tr}(c/z^2)=0\). If \(c=z^2\), this trace is 1 because \(m\) is odd. If \(c=zb\), none of \(0,1,z\) can solve that equation: at 0 or \(z\) the left side is nonzero; at 1 its residual is \(1+z^2\ne0\). So the required trace condition is \(\operatorname{Tr}(b/z)=1\), equivalently \(\operatorname{Tr}(1/z)=0\). Pairs of two nonzero outside points give no forbidden zero, and \((0,y)\) for an outside point has \(1\ne y^2\). Directly, the remaining pairs \((0,z),(1,z)\) pass for either candidate: the only possible added equation for \((0,z)\) in the second case is \(1+z+z^2=0\), impossible in odd degree.

The top Boolean coefficient of a vector-valued map is the sum of all its values. Here it is \(1+b+c=z+c\), which equals \(z(z+1)\) or \(z^2\), both nonzero. Thus every sparsest repair has degree \(m\), strengthening the [quadratic obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796923823679999) within this sparse class. Scaling back multiplies the number of repairs by \(2^m-1\), one for each nonzero value at 0.

## The extra family is counted by an elliptic trace

Write \(q=2^m\), \(\chi(x)=(-1)^{\operatorname{Tr}(x)}\). The first choice has \(q/2-1\) parameters. The second is counted by \(\operatorname{Tr}(z)=\operatorname{Tr}(z^{-1})=0\) on \(F^\times\), hence by
\[
 \frac{q-3+\sum_{z\ne0}\chi(z+z^{-1})}{4}.
\]
The sum is minus the Frobenius trace of \(E:y^2+xy=x^3+1\), an instance of the [binary Kloosterman/elliptic correspondence](https://www.cecm.sfu.ca/~lisonek/C3.html). Directly, at \(x\ne0\) divide by \(x^2\) and use \(\operatorname{Tr}(1/x^2)=\operatorname{Tr}(1/x)\); there are \(1+\chi(x+x^{-1})\) readings of \(y\). The missing affine point over \(x=0\) and the point at infinity give \(\#E(F)=q+1+\sum\chi\). Over \(\mathbf F_2\) the curve has four points, trace \(-1\), hence characteristic polynomial \(X^2+X+2\), giving the stated trace recursion. Direct exhaustive pair checks on the candidate tables over \(q=8,32,128\) return respectively \(3,25,91\), with \(0,10,28\) of the added type.

This classifies sparsest slice corrections, not all successful corrections or their abstract lift isomorphism classes. The [simultaneous Pell zigzag](https://github.com/eliottcassidy2000/math/commit/d47b8053622cb3ef5610630178ea09ebf49c8b07) suggested keeping both forbidden readings, and the [Kloosterman-style paired norm return](https://github.com/eliottcassidy2000/math/commit/cc192c4c97251063e385af95bc2dc38e3a9eee07) suggested retaining the joint trace of \(z,z^{-1}\) rather than estimating the extra family independently.
