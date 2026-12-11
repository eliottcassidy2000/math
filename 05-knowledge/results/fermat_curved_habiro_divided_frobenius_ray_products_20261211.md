# Products of primitive divided-Frobenius classes read an integral determinant

The [additive divided-Frobenius table](./fermat_curved_habiro_divided_frobenius_ray_duality_20261211.md) leaves a positive primitive-ray module in both \(H^1(F_1)\) and \(H^2(F_2)\). The first of these is not square-zero as a collection of generators. The product of two primitive positive-ray classes is nonzero exactly when their exponent vectors are linearly independent over \(\mathbf Q\), and its whole primitive output has an explicit support. This is a computation in the curved integral log model.

Write \(X^v=u^{v_1}t^{v_2}\), and identify exponent vectors with constant log one-forms using \(d\log u,d\log t\). Let \(v,w\in\mathbf Z^2\setminus p\mathbf Z^2\) be lexicographically positive. Write \(\operatorname{pr}(a)=a/p^{\min_i v_p(a_i)}\) for the \(p\)-primitive representative of a nonzero address. For \(e_v,e_w\) the primitive monomial generators of the \(P_+\) summand of \(H^1(F_1)\), their product has zero constant component and has \(P_+\)-coordinate
\[
 (e_v e_w)_{P_+}=
 \det(v,w)\left[
 X^{\operatorname{pr}(v+w)}
 +\sum_{n\ge1}X^{v+p^n w}
 +\sum_{n\ge1}X^{p^n v+w}
 \right].                                                   \tag{1}
\]
The two infinite families are supported on primitive exponents automatically. The determinant gives the coefficient even when the first exponent, \(v+w\), is not primitive; dividing its address does not divide the coefficient in (1).

## A cup model and a representative

Put \(i_m=\mathrm{incl}:N_mD\to D\) and \(\psi_m=\Phi/p^m\). Both are multiplicative across weights \(m\), since \(N_mD^i\,N_nD^j\subseteq N_{m+n}D^{i+j}\). In the usual cochain model of the fibre, a cocycle is a pair \((x,y)\) of degrees \(j,j-1\) satisfying \(dx=0\), \(dy=i_m(x)-\psi_m(x)\). One cup representative for its product with \((x',y')\) is
\[
 \bigl(xx',\,y\,i_n(x')+(-1)^j\psi_m(x)y'\bigr).
\]
Indeed the homotopy terms telescope between the two multiplicative maps. To check compatibility beyond cocycles, use the fibre differential \((x,y)\mapsto(dx,(i_m-\psi_m)x-dy)\); substitution gives the graded Leibniz rule. The displayed convention fixes the overall sign of (1).

For the class \(e_v\), take \(y_v=X^v\) and
\[
 x_v=v\sum_{j\ge0}X^{p^jv}.
\]
It is allowed by the positive-ray support theorem, closed because each exponent is parallel to \(v\), and satisfies \(x_v-Tx_v=dX^v\). In degree one on \(F_1\), \(\psi_1=T\). Thus for \(e_v e_w\) the second component is
\[
 y_{v,w}=
 w\sum_{n\ge0}X^{v+p^n w}-
 v\sum_{n\ge1}X^{p^n v+w}.
\]
Each sum is an allowed family, as a translate of an allowed ray. This is the same separation between independent address variables and their output constraint that Euclid's two-rooted-count observation suggested trying here.

## Read the weight-two result

For weight two the nonconstant fibre is the shifted cokernel complex computed in the divided-fibre note. In \(H^2\), project the second component in cochain degree one from \(S\) to \(Q_1=S/(p-T)S\), which sends an exponent \(a=p^s a'\) to \(p^s\) times its coefficient at primitive \(a'\). On the positive primitive cone, the remaining cohomology is the complement to the primitive wedge line in degree one; its canonical scalar coordinate is to wedge the coefficient with the primitive exponent, in the order exponent then coefficient, using the ordered log basis. This functional kills the image of degree zero and is surjective pointwise because the exponent is primitive.

Consequently an original monomial with exponent \(a\) and vector coefficient \(z\) contributes \(\det(a',p^s z)=\det(a,z)\) at \(a'\). The first family contributes \(\det(v+p^n w,w)=\det(v,w)\), and the second contributes \(\det(p^n v+w,-v)=\det(v,w)\). This proves (1), including the primitive reduction at \(v+w\). If \(v,w\) are linearly independent, the three address lists in (1) are disjoint: compare coefficients of \(v,w\) in each candidate equality, noting the first address uses coefficients \(p^{-s},p^{-s}\). The determinant is then nonzero in \(\mathbf Z_p\), so the product survives. If the two vectors are dependent, the determinant kills every coefficient.

For example \((1,0),(0,1)\) give a coefficient 1 at \((1,1)\), \((1,p^n)\), and \((p^n,1)\) for \(n\ge1\). Thus a degree-one class on each coordinate axis produces a genuinely two-variable output, although the additive classification came from independent one-dimensional rays.

This does not identify these fibres with the syntomic Tate twists or with the genuine analytic Habiro realization. It makes a comparison target more specific: any proposed multiplicative comparison has to account for these mixed-ray terms, not merely match additive ranks.
