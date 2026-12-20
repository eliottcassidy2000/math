# The Paley triangle stays unchanged on odd extensions and dissolves on even ones

Let \(q\equiv3\bmod4\), and let \(a,b,c\) be distinct elements of \(\mathbb F_q\), the roots of a split elliptic cubic. For odd \(n\), their directed Paley triangle in \(\mathbb F_{q^n}\) is the same triangle as over \(\mathbb F_q\). For even \(n\), all six ordered differences are squares, so there is no directed triangle on these roots in the field's quadratic-residue graph. This exactly explains why the [Paley triangle extension law](https://github.com/eliottcassidy2000/math/commit/1db907be3c58617dcd02eba9fe69ae0091f47f08) needs to retain the *base* orientation for the even-extension torsion factors.

For \(z\in\mathbb F_q^\times\) the extended quadratic character satisfies
\[
 \chi_{q^n}(z)=\chi_q(z)^{1+q+\cdots+q^{n-1}}=\chi_q(z)^n .
\]
This follows by writing \((q^n-1)/2\) as \((q-1)/2\) times the geometric sum and using that \(q\) is odd. All ordered differences of the original roots belong to \(\mathbb F_q^\times\), so this proves both cases, including the disappearance of the orientation for pairs, not merely for triangles. The nonsquare scaling that exchanges a curve and its twist is itself square in every even extension.

There is a related base information bound when \(q\equiv3\bmod8\) and the triangle is transitive. If the marked twist pair has counts \(N,N'\), set \(k=\nu_2(N)-1,l=\nu_2(N')-1\). One of \(k,l\) is exactly two and the other is at least three, because \(N+N'=2(q+1)\) has valuation three and both summands are divisible by eight. Thus even though the triangle cannot be reconstructed in the extension's residue graph, the unordered \(2\)-primary factor exponents there are
\[
 \{2+e,\ \nu_2(NN')-4+e\},\qquad e=\nu_2(n)\ge1.
\]
In fact \(k+l=\nu_2(NN')-2\), so the unknown larger exponent is obtained by subtracting the fixed smaller one. The unordered extension factors can therefore be computed from the **single symmetric product valuation**; the separate base valuations are needed only to say which side carries the larger factor. This specialization is false without qualification for the other residue class \(q\equiv7\bmod8\), where the sum no longer fixes the smaller valuation at three. These results explain a local loss of marked orientation, not an inference about rational rank or global torsion.
