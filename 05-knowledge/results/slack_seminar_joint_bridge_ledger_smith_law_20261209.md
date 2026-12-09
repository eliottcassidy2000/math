# The joint Smith law for several bridge readings

The scalar Smith theorem was [independently obtained in the seminar by Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1796856907926079?thread_ts=1796855245.499679). Keeping a vector of readings instead of taking a linear combination gives a new integral budget. This makes the comparison with a matrix retaining data that a scalar trace loses exact in the bridge model.

Let the mask weights take values in \(\mathbb Z^q\), and use missing-set coefficients \(\alpha_T\in\mathbb Z^q\). Discard the constant coefficient and all zero coefficients. Write \(r\) for the number remaining, \(G=\sum_T\mathbb Z\alpha_T\subseteq\mathbb Z^q\) for their span, \(s=\operatorname{rank}G\), \(g_T\) for the gcd of the coordinates of \(\alpha_T\), and \(g_*\) for the gcd of all the coordinates of all the coefficients. The case \(r=0\) is the zero matrix. Otherwise, form the **stacked** Hankel matrix with rows indexed by \(u\) and columns indexed by \((v,i)\), its entry being the \(i\)-th component of the closed score on \(uv\).

Its nonzero diagonal presentation is
\[
 g_*,\qquad
 \text{the }s\text{ nonzero Smith factors of }G\hookrightarrow\mathbb Z^q,\qquad
 \bigl(g_T\text{ six times for each live }T\bigr).
\]
As usual, sort local valuations separately to put the list in Smith order. In particular its rational rank is \(1+s+6r\), and for \(q=1\) this recovers the two scalar gcd directions. It measures stacking the output coordinates, not averaging their ranks.

## Proof

Use the same six Boolean boundary features per \(T\) as in the [scalar proof](slack_seminar_weighted_bridge_smith_law_20261209.md), together with the constant feature and the vector internal score. The feature lattice spanned by words is
\[
 F=\mathbb Z\oplus G\oplus\mathbb Z^{6r}.
\]
The insertion motifs produce the pure internal scores \(w(M)-w(E)\), whose integer span is \(G\) by Boolean inversion. The remaining features span integrally by the same anchored and anchorless mask tests.

The stacked columns span the image of \(F\otimes(\mathbb Z^q)^*\) under the bilinear score map. On the six coordinates for a fixed \(T\), the three signed exchanges pair with the vector \(\alpha_T\). Pairing with the \(q\) coordinate functionals therefore generates exactly \(g_T\mathbb Z\) in each of the six output positions of the row dual, independently. The two types of base features decouple: a column in the internal-score summand paired with the row constant gives the ideal \(g_*\mathbb Z\); a column in the constant summand paired with the row internal score gives the restriction map \((\mathbb Z^q)^*\to G^*\). The latter has the same nonzero Smith factors as the inclusion of \(G\). All these blocks are supported on independent row directions. This proves the integral formula, including the possible common divisibility shared by different readings.

For example, with two readings and coefficient vectors \((2,0),(0,3),(2,3)\), the accumulated score lattice is \(2\mathbb Z\oplus3\mathbb Z\) and its Smith factors are \(1,6\). The joint base has three directions with diagonal \(1,1,6\); the interaction scales are \(2,3,1\), each repeated six times. This is a torsion calculation for the bridge model, not an inference about an absolute shtuka.
